# ==========================================================
# EXPERIMENT 08
# Self-Interstitial Formation Energy Analysis
# ==========================================================

from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]

OUTPUT = ROOT / "outputs"
FIGURES = ROOT / "figures" / "08_interstitial"

FIGURES.mkdir(parents=True, exist_ok=True)

# ----------------------------------------------------------
# 1. Load results
# ----------------------------------------------------------

df = pd.read_csv(
    OUTPUT / "08_interstitial_results.csv"
)

df = df.sort_values(
    ["configuration", "size"]
).reset_index(drop=True)

sizes = [6, 8, 10, 12, 16]

configs = [
    "tetrahedral",
    "octahedral",
    "dumbbell100",
    "dumbbell110",
    "dumbbell111",
    "crowdion111"
]

labels = {
    "tetrahedral": "Tetrahedral",
    "octahedral": "Octahedral",
    "dumbbell100": "[100] Dumbbell",
    "dumbbell110": "[110] Dumbbell",
    "dumbbell111": "[111] Dumbbell",
    "crowdion111": "[111] Crowdion"
}

# ----------------------------------------------------------
# 2. Validate dataset
# ----------------------------------------------------------

expected = {
    (n, c)
    for n in sizes
    for c in configs
}

actual = set(
    zip(df["size"], df["configuration"])
)

if actual != expected or len(df) != 30:
    raise ValueError(
        "Incomplete or duplicated simulation dataset."
    )

numeric = df.select_dtypes(include=np.number)

if not np.isfinite(numeric.to_numpy()).all():
    raise ValueError("Non-finite numerical results.")

if not np.all(
    df["Nperfect"] == 2 * df["size"]**3
):
    raise ValueError("Incorrect perfect atom counts.")

if not np.all(
    df["Ndefect"] - df["Nperfect"] == 1
):
    raise ValueError("Incorrect interstitial atom counts.")

if not np.all(df["Erelax"] >= -1e-6):
    raise ValueError("Energy increased during relaxation.")

if not np.all(df["Ef_relaxed"] > 0):
    raise ValueError("Non-positive formation energy.")

# ----------------------------------------------------------
# 3. Independently verify formation energies
# ----------------------------------------------------------

df["Ef_verified"] = (
    df["Erelaxed"]
    - df["Ndefect"]
    / df["Nperfect"]
    * df["Eperfect"]
)

if not np.allclose(
    df["Ef_verified"],
    df["Ef_relaxed"],
    atol=1e-6,
    rtol=0
):
    raise ValueError(
        "Formation energy verification failed."
    )

# ----------------------------------------------------------
# 4. Largest-cell reference energies
# ----------------------------------------------------------

reference = (
    df[df["size"] == max(sizes)]
    .set_index("configuration")["Ef_relaxed"]
)

df["reference_energy"] = (
    df["configuration"].map(reference)
)

df["error_meV"] = (
    abs(
        df["Ef_relaxed"]
        - df["reference_energy"]
    ) * 1000
)

# ----------------------------------------------------------
# 5. Energy ranking
# ----------------------------------------------------------

ranking = (
    df[df["size"] == max(sizes)]
    .sort_values("Ef_relaxed")
    .copy()
)

minimum = ranking["Ef_relaxed"].min()

ranking["relative_energy"] = (
    ranking["Ef_relaxed"] - minimum
)

print("\nSELF-INTERSTITIAL RESULTS\n")

print(
    df[
        [
            "size",
            "configuration",
            "Ef_unrelaxed",
            "Ef_relaxed",
            "Erelax",
            "Fmax",
            "error_meV"
        ]
    ].to_string(index=False)
)

print("\nLARGEST-CELL ENERGY RANKING\n")

print(
    ranking[
        [
            "configuration",
            "Ef_relaxed",
            "relative_energy",
            "Fmax"
        ]
    ].to_string(index=False)
)

best = ranking.iloc[0]

print(
    "\nLowest-energy initial configuration:",
    best["configuration"]
)

print(
    f"Formation energy: "
    f"{best['Ef_relaxed']:.6f} eV"
)

# Residual force diagnostic

force_limit = 1e-5

bad = df[df["Fmax"] > force_limit]

if not bad.empty:
    print("\nWARNING: Residual force exceeds tolerance.")
    print(
        bad[
            ["size", "configuration", "Fmax"]
        ].to_string(index=False)
    )

# ----------------------------------------------------------
# 6. Figure settings
# ----------------------------------------------------------

plt.rcParams.update({
    "font.size": 12,
    "axes.labelsize": 13,
    "axes.titlesize": 14,
    "legend.fontsize": 10,
    "figure.dpi": 150
})

def save_figure(name):

    plt.tight_layout()

    plt.savefig(
        FIGURES / name,
        dpi=300,
        bbox_inches="tight"
    )

    plt.close()

# ----------------------------------------------------------
# 7. Formation energy comparison
# ----------------------------------------------------------

x = np.arange(len(ranking))

plt.figure(figsize=(10, 6))

plt.bar(
    x - 0.18,
    ranking["Ef_unrelaxed"],
    width=0.36,
    label="Unrelaxed"
)

plt.bar(
    x + 0.18,
    ranking["Ef_relaxed"],
    width=0.36,
    label="Relaxed"
)

plt.xticks(
    x,
    [labels[c] for c in ranking["configuration"]],
    rotation=25,
    ha="right"
)

plt.ylabel("Formation energy (eV)")
plt.title("Self-Interstitial Formation Energies")
plt.legend()
plt.grid(axis="y", alpha=0.25)

save_figure("08_formation_energy.pdf")

# ----------------------------------------------------------
# 8. Supercell convergence
# ----------------------------------------------------------

plt.figure(figsize=(9, 6))

for config in configs:

    sub = df[df["configuration"] == config]

    plt.plot(
        sub["Nperfect"],
        sub["Ef_relaxed"],
        "o-",
        label=labels[config]
    )

plt.xlabel("Number of atoms")
plt.ylabel("Formation energy (eV)")
plt.title("Self-Interstitial Finite-Size Convergence")
plt.legend()
plt.grid(alpha=0.3)

save_figure("08_size_convergence.pdf")

# ----------------------------------------------------------
# 9. Relaxation energy
# ----------------------------------------------------------

plt.figure(figsize=(9, 6))

for config in configs:

    sub = df[df["configuration"] == config]

    plt.plot(
        sub["Nperfect"],
        sub["Erelax"],
        "o-",
        label=labels[config]
    )

plt.xlabel("Number of atoms")
plt.ylabel("Relaxation energy (eV)")
plt.title("Interstitial Atomic Relaxation")
plt.legend()
plt.grid(alpha=0.3)

save_figure("08_relaxation_energy.pdf")

# ----------------------------------------------------------
# 10. Convergence error
# ----------------------------------------------------------

plt.figure(figsize=(9, 6))

for config in configs:

    sub = df[df["configuration"] == config]

    plt.plot(
        sub["Nperfect"],
        sub["error_meV"],
        "o-",
        label=labels[config]
    )

plt.axhline(
    1.0,
    linestyle="--",
    label="1 meV tolerance"
)

plt.xlabel("Number of atoms")
plt.ylabel("Convergence error (meV)")
plt.title("Finite-Size Convergence Error")
plt.legend()
plt.grid(alpha=0.3)

save_figure("08_convergence_error.pdf")

# ----------------------------------------------------------
# 11. Relative energy ranking
# ----------------------------------------------------------

plt.figure(figsize=(9, 6))

plt.barh(
    [labels[c] for c in ranking["configuration"]],
    ranking["relative_energy"]
)

plt.gca().invert_yaxis()

plt.xlabel("Energy above lowest configuration (eV)")
plt.title("Relative Self-Interstitial Stability")
plt.grid(axis="x", alpha=0.3)

save_figure("08_energy_ranking.pdf")

# ----------------------------------------------------------
# 12. Export processed results
# ----------------------------------------------------------

df.to_csv(
    OUTPUT / "08_interstitial_processed.csv",
    index=False
)

ranking.to_csv(
    OUTPUT / "08_interstitial_ranking.csv",
    index=False
)

print("\nAll five figures generated successfully.")