"""Audit Experiment 06 saved NPT trajectories and RDF, without altering raw data."""
import argparse
import csv
import json
from pathlib import Path

import numpy as np

TEMPERATURES = range(100, 1001, 100)
PROPERTIES = ("temperature_K", "pressure_bar", "volume_A3", "density_g_cm3",
              "lattice_A", "potential_eV_atom", "kinetic_eV_atom", "total_eV_atom")
BLOCK_SIZES = (10, 25, 50, 100)


def read_thermal(path):
    data = np.loadtxt(path, comments="#", ndmin=2)
    if data.shape != (501, 9) or not np.isfinite(data).all():
        raise ValueError(f"{path}: expected 501 finite rows and 9 columns")
    if not np.array_equal(data[:, 0], np.arange(30000, 80001, 100)):
        raise ValueError(f"{path}: incorrect production timesteps")
    data = data[1:, 1:]  # exclude initial boundary
    if np.any(data[:, [0, 2, 3, 4]] <= 0) or not np.allclose(
        data[:, 2], 1000 * data[:, 4] ** 3, rtol=2e-5
    ) or not np.allclose(data[:, 7], data[:, 5] + data[:, 6], atol=2e-5, rtol=0):
        raise ValueError(f"{path}: inconsistent thermodynamic quantities")
    return data


def block_sem(values, size):
    blocks = values.reshape(-1, size).mean(axis=1)
    return float(blocks.std(ddof=1) / np.sqrt(len(blocks)))


def effective_samples(values):
    # Initial-positive paired autocorrelation estimate; diagnostic, not a precise CI.
    x = values - values.mean()
    variance = np.dot(x, x)
    if variance == 0:
        return float(len(x))
    acf = np.correlate(x, x, mode="full")[len(x)-1:] / variance
    pair_sum = 0.0
    for lag in range(1, len(x)-1, 2):
        pair = acf[lag] + acf[lag+1]
        if pair <= 0:
            break
        pair_sum += pair
    return float(len(x) / (1 + 2 * pair_sum))


def diagnostics(values):
    sems = [block_sem(values, n) for n in BLOCK_SIZES]
    first, second = np.split(values, 2)
    difference = float(second.mean() - first.mean())
    uncertainty = np.hypot(block_sem(first, 50), block_sem(second, 50))
    half_z = abs(difference) / uncertainty if uncertainty else (0.0 if difference == 0 else float("inf"))
    ess = effective_samples(values)
    ratio = sems[-1] / sems[-2] if sems[-2] else (1.0 if sems[-1] == 0 else float("inf"))
    warnings = []
    if ess < 50:
        warnings.append("LOW_ESS")
    if half_z > 2.5:
        warnings.append("HALF_SHIFT")
    if not (2/3 <= ratio <= 1.5):
        warnings.append("BLOCK_SEM_SENSITIVE")
    return dict(mean=float(values.mean()), first_half=float(first.mean()),
                second_half=float(second.mean()), half_difference=difference,
                half_shift_z=float(half_z), effective_samples=ess,
                **{f"sem_{n*0.1:g}ps": sem for n, sem in zip(BLOCK_SIZES, sems)},
                sem_ratio_10ps_to_5ps=ratio, flags=";".join(warnings))


def read_rdf(path):
    lines = [line.split() for line in path.read_text().splitlines()
             if line.strip() and not line.lstrip().startswith("#")]
    steps, blocks = [], []
    i = 0
    while i < len(lines):
        if len(lines[i]) != 2:
            raise ValueError("invalid RDF block header")
        step, count = map(int, lines[i])
        i += 1
        if count != 400 or i + count > len(lines):
            raise ValueError("incomplete RDF block")
        block = np.array(lines[i:i+count], dtype=float)
        if block.shape != (400, 4) or not np.isfinite(block).all():
            raise ValueError("nonfinite or malformed RDF values")
        if not np.array_equal(block[:, 0], np.arange(1, 401)):
            raise ValueError("unexpected RDF bin indices")
        if not np.allclose(block[:, 1], (np.arange(400)+0.5)*0.02, atol=1e-5, rtol=0):
            raise ValueError("unexpected radial grid")
        if np.any(block[:, 2:] < 0) or np.any(np.diff(block[:, 3]) < -1e-5):
            raise ValueError("negative RDF or nonmonotonic coordination")
        steps.append(step)
        blocks.append(block)
        i += count
    if steps != [40000, 50000, 60000, 70000, 80000]:
        raise ValueError(f"expected five RDF blocks, got {steps}")
    return np.stack(blocks)


def write_csv(path, rows):
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def audit(input_dir, output_dir):
    output_dir.mkdir(parents=True, exist_ok=True)
    metrics, rdf_status, thermal_errors = [], [], []
    for temp in TEMPERATURES:
        try:
            thermal = read_thermal(input_dir / f"thermal_{temp}K.dat")
            for name, values in zip(PROPERTIES, thermal.T):
                metrics.append(dict(target_K=temp, property=name, **diagnostics(values)))
        except (OSError, ValueError) as exc:
            thermal_errors.append(f"{temp} K: {exc}")
        path = input_dir / f"rdf_{temp}K.dat"
        try:
            blocks = read_rdf(path)
            rdf_status.append(dict(target_K=temp, status="VALID", blocks=len(blocks), reason=""))
        except (OSError, ValueError) as exc:
            rdf_status.append(dict(target_K=temp, status="MISSING" if not path.exists() else "INVALID",
                                   blocks=0, reason="file missing" if not path.exists() else str(exc)))
    if metrics:
        write_csv(output_dir / "thermal_statistical_diagnostics.csv", metrics)
    write_csv(output_dir / "rdf_validation.csv", rdf_status)
    summary = {
        "thermodynamic_temperatures_valid": len(metrics)//len(PROPERTIES),
        "thermodynamic_errors": thermal_errors,
        "property_series_checked": len(metrics),
        "series_flagged": sum(bool(r["flags"]) for r in metrics),
        "flag_counts": {flag: sum(flag in r["flags"] for r in metrics)
                        for flag in ("LOW_ESS", "HALF_SHIFT", "BLOCK_SEM_SENSITIVE")},
        "rdf_temperatures_valid": sum(r["status"] == "VALID" for r in rdf_status),
        "independent_replication": "NOT ASSESSED",
        "status": "INCOMPLETE" if thermal_errors or any(r["flags"] for r in metrics)
                  or any(r["status"] != "VALID" for r in rdf_status) else "DIAGNOSTICS PASSED; REPLICATION PENDING",
    }
    (output_dir / "validation_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    return summary


if __name__ == "__main__":
    root = Path(__file__).resolve().parents[1]
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, default=root / "outputs")
    parser.add_argument("--output", type=Path, default=root / "outputs" / "06_validation")
    parser.add_argument("--strict", action="store_true", help="exit nonzero on incomplete diagnostics")
    args = parser.parse_args()
    summary = audit(args.input, args.output)
    print(json.dumps(summary, indent=2))
    if args.strict and summary["status"] == "INCOMPLETE":
        raise SystemExit(1)
