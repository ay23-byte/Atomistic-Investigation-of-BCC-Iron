# ==========================================================
# EXPERIMENT 07
# Vacancy Formation Energy Analysis
# ==========================================================

from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]

OUTPUT = ROOT / "outputs"
FIGURES = ROOT / "figures" / "07_vacancy"

FIGURES.mkdir(parents=True, exist_ok=True)

# ----------------------------------------------------------
# 1. Load simulation results
# ----------------------------------------------------------

df = pd.read_csv(
    OUTPUT / "07_vacancy_results.csv"
)

df = df.sort_values("size").reset_index(drop=True)

# ----------------------------------------------------------
# 2. Validate results
# ----------------------------------------------------------

expected_sizes = [4, 6, 8, 10, 12, 16]

if df["size"].tolist() != expected_sizes:
    raise ValueError("Incomplete convergence dataset.")

if not np.isfinite(df.to_numpy()).all():
    raise ValueError("Non-finite simulation results.")

assert np.all(
    df["Nperfect"] == 2 * df["size"]**3
)

assert np.all(
    df["Nperfect"] - df["Ndefect"] == 1
)

assert np.all(
    df["Erelax"] >= -1e-6
)

assert np.all(
    df["Ev_relaxed"] > 0
)

# Independent calculation

df["Ev_verified"] = (
    df["Erelaxed"]
    - df["Ndefect"]
    / df["Nperfect"]
    * df["Eperfect"]
)

assert np.allclose(
    df["Ev_verified"],
    df["Ev_relaxed"],
    atol=1e-7,
    rtol=0
)

# ----------------------------------------------------------
# 3. Calculate finite-size convergence
# ----------------------------------------------------------

reference = df["Ev_relaxed"].iloc[-1]

df["error_meV"] = (
    abs(df["Ev_relaxed"] - reference) * 1000
)

print("\nVACANCY FORMATION ENERGY RESULTS\n")

print(df[
    [
        "size",
        "Nperfect",
        "Ev_unrelaxed",
        "Ev_relaxed",
        "Erelax",
        "error_meV"
    ]
].to_string(index=False))

print(
    f"\nLargest-cell vacancy energy: "
    f"{reference:.6f} eV"
)

# ----------------------------------------------------------
# 4. Plot vacancy formation energy
# ----------------------------------------------------------

plt.figure(figsize=(8, 6))

plt.plot(
    df["Nperfect"],
    df["Ev_relaxed"],
    "o-",
    label="Relaxed vacancy"
)

plt.plot(
    df["Nperfect"],
    df["Ev_unrelaxed"],
    "s--",
    label="Unrelaxed vacancy"
)

plt.xlabel("Number of atoms")
plt.ylabel("Vacancy formation energy (eV)")
plt.title("Finite-Size Convergence of BCC Iron Vacancy")
plt.legend()
plt.grid(alpha=0.3)
plt.tight_layout()

plt.savefig(
    FIGURES / "07_vacancy_convergence.pdf",
    dpi=300
)

plt.close()

# ----------------------------------------------------------
# 5. Vacancy concentration dependence
# ----------------------------------------------------------

plt.figure(figsize=(8, 6))

plt.plot(
    df["concentration"],
    df["Ev_relaxed"],
    "o-"
)

plt.xlabel("Vacancy concentration (%)")
plt.ylabel("Vacancy formation energy (eV)")
plt.title("Vacancy Concentration Dependence")
plt.grid(alpha=0.3)
plt.tight_layout()

plt.savefig(
    FIGURES / "07_vacancy_concentration.pdf",
    dpi=300
)

plt.close()

# ----------------------------------------------------------
# 6. Relaxation energy
# ----------------------------------------------------------

plt.figure(figsize=(8, 6))

plt.plot(
    df["Nperfect"],
    df["Erelax"],
    "o-"
)

plt.xlabel("Number of atoms")
plt.ylabel("Relaxation energy (eV)")
plt.title("Atomic Relaxation Around a Vacancy")
plt.grid(alpha=0.3)
plt.tight_layout()

plt.savefig(
    FIGURES / "07_relaxation_energy.pdf",
    dpi=300
)

plt.close()

# ----------------------------------------------------------
# 7. Convergence error
# ----------------------------------------------------------

plt.figure(figsize=(8, 6))

plt.plot(
    df["Nperfect"],
    df["error_meV"],
    "o-"
)

plt.axhline(
    1.0,
    linestyle="--",
    label="1 meV tolerance"
)

plt.xlabel("Number of atoms")
plt.ylabel("Difference from largest cell (meV)")
plt.title("Vacancy Energy Convergence Error")
plt.legend()
plt.grid(alpha=0.3)
plt.tight_layout()

plt.savefig(
    FIGURES / "07_convergence_error.pdf",
    dpi=300
)

plt.close()

# ----------------------------------------------------------
# 8. Save processed results
# ----------------------------------------------------------

df.to_csv(
    OUTPUT / "07_vacancy_processed.csv",
    index=False
)

print("\nAll figures generated successfully.")