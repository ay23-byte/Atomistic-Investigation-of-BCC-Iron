
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

from scipy.signal import find_peaks

# ==========================================================
# Experiment 04: RDF Analysis
# ==========================================================

ROOT = Path(__file__).resolve().parents[1]

OUTPUTS = ROOT / "outputs"
FIGURES = ROOT / "figures" / "04_structure"

FIGURES.mkdir(parents=True, exist_ok=True)

RDF_FILE = OUTPUTS / "bulk_fe_rdf.dat"

a = 2.86650002734819

# ----------------------------------------------------------
# Read LAMMPS fix ave/time vector output
# ----------------------------------------------------------

def read_rdf(filename):

    lines = [
        line.strip()
        for line in filename.read_text().splitlines()
        if line.strip() and not line.startswith("#")
    ]

    blocks = []
    i = 0

    while i < len(lines):

        header = lines[i].split()

        if len(header) != 2:
            raise ValueError("Unexpected RDF block header")

        timestep = int(header[0])
        nrows = int(header[1])

        block = np.array([
            list(map(float, row.split()))
            for row in lines[i + 1:i + 1 + nrows]
        ])

        if block.shape != (nrows, 4):
            raise ValueError("Incomplete or invalid RDF block")

        blocks.append((timestep, block))

        i += nrows + 1

    if not blocks:
        raise ValueError("No RDF data found")

    return blocks[-1][1]


data = read_rdf(RDF_FILE)

r = data[:, 1]
g = data[:, 2]
coordination = data[:, 3]

dr = np.median(np.diff(r))

# ----------------------------------------------------------
# Theoretical BCC neighbor shells
# ----------------------------------------------------------

theoretical_r = a * np.array([
    np.sqrt(3) / 2,
    1.0,
    np.sqrt(2),
    np.sqrt(11) / 2,
    np.sqrt(3),
    2.0
])

theoretical_cn = np.array([
    8, 6, 12, 24, 8, 6
])

# ----------------------------------------------------------
# Detect RDF peaks
# ----------------------------------------------------------

peaks, _ = find_peaks(
    g,
    height=0.01,
    prominence=0.01
)

peak_r = r[peaks]

results = []

for i, (rt, cn) in enumerate(
    zip(theoretical_r, theoretical_cn)
):

    # Match simulated peak with theoretical shell

    nearest = np.argmin(
        np.abs(peak_r - rt)
    )

    rs = peak_r[nearest]

    if abs(rs - rt) > 2 * dr:
        raise ValueError(
            f"No matching peak for shell {i + 1}"
        )

    # Integrate coordination number across shell

    lower = rt - 0.04
    upper = rt + 0.04

    before = np.searchsorted(r, lower) - 1
    after = np.searchsorted(r, upper, side="right") - 1

    cn_before = (
        coordination[before] if before >= 0 else 0.0
    )

    cn_after = coordination[after]

    simulated_cn = cn_after - cn_before

    error = abs(rs - rt)

    relative_error = 100 * error / rt

    results.append({
        "Shell": i + 1,
        "Theory_distance_A": rt,
        "Simulation_distance_A": rs,
        "Absolute_error_A": error,
        "Relative_error_percent": relative_error,
        "Theory_CN": cn,
        "Simulation_CN": simulated_cn
    })

df = pd.DataFrame(results)

df.to_csv(
    OUTPUTS / "bulk_fe_rdf_validation.csv",
    index=False
)

# ----------------------------------------------------------
# Figure 1: Radial distribution function
# ----------------------------------------------------------

fig, ax = plt.subplots(figsize=(10, 6))

ax.plot(
    r, g,
    color="navy",
    linewidth=1.4,
    label="LAMMPS RDF"
)

for i, rt in enumerate(theoretical_r):

    ax.axvline(
        rt,
        color="red",
        linestyle="--",
        alpha=0.5,
        label="Theoretical shells" if i == 0 else None
    )

ax.set_xlabel("Radial distance (Angstrom)")
ax.set_ylabel("Radial distribution function g(r)")
ax.set_title("Radial Distribution Function of BCC Iron")

ax.set_xlim(0, 8)

ax.legend()
ax.grid(alpha=0.2)

fig.tight_layout()

fig.savefig(
    FIGURES / "bulk_fe_rdf.png",
    dpi=300
)

fig.savefig(
    FIGURES / "bulk_fe_rdf.pdf"
)

# ----------------------------------------------------------
# Figure 2: Cumulative coordination number
# ----------------------------------------------------------

fig, ax = plt.subplots(figsize=(10, 6))

ax.step(
    r,
    coordination,
    where="mid",
    color="darkgreen",
    linewidth=1.8,
    label="LAMMPS"
)

for rt, cn in zip(
    theoretical_r,
    np.cumsum(theoretical_cn)
):

    ax.scatter(
        rt + dr,
        cn,
        color="red",
        zorder=5
    )

ax.set_xlabel("Radial distance (Angstrom)")
ax.set_ylabel("Cumulative coordination number")
ax.set_title("Coordination Shells of BCC Iron")

ax.grid(alpha=0.2)
ax.legend()

fig.tight_layout()

fig.savefig(
    FIGURES / "bulk_fe_coordination.png",
    dpi=300
)

# ----------------------------------------------------------
# Figure 3: Theory versus simulation
# ----------------------------------------------------------

fig, ax = plt.subplots(figsize=(8, 5))

x = np.arange(len(df))

ax.bar(
    x - 0.18,
    df["Theory_CN"],
    width=0.36,
    label="Theory"
)

ax.bar(
    x + 0.18,
    df["Simulation_CN"],
    width=0.36,
    label="Simulation"
)

ax.set_xticks(x)
ax.set_xticklabels(df["Shell"])

ax.set_xlabel("Neighbor shell")
ax.set_ylabel("Coordination number")
ax.set_title("BCC Coordination Number Validation")

ax.legend()
ax.grid(axis="y", alpha=0.2)

fig.tight_layout()

fig.savefig(
    FIGURES / "bulk_fe_cn_validation.png",
    dpi=300
)

# ----------------------------------------------------------
# Numerical validation
# ----------------------------------------------------------

distance_pass = np.all(
    df["Absolute_error_A"] <= dr / 2 + 1e-6
)

coordination_pass = np.allclose(
    df["Theory_CN"],
    df["Simulation_CN"],
    atol=0.01,
    rtol=0
)

print("\n========== RDF VALIDATION ==========\n")

print(df.to_string(index=False))

print(f"\nRadial bin width: {dr:.6f} A")

print(
    "Maximum distance error:",
    df["Absolute_error_A"].max(),
    "A"
)

print("Distance validation:", distance_pass)
print("Coordination validation:", coordination_pass)

if distance_pass and coordination_pass:
    print("\nEXPERIMENT 04: PASSED")
else:
    print("\nEXPERIMENT 04: REVIEW REQUIRED")

plt.show()
