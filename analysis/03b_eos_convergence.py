
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

from scipy.optimize import curve_fit
from pathlib import Path

root = Path(__file__).resolve().parents[1]
figure_dir = root / "figures" / "03_equation_of_state"
figure_dir.mkdir(parents=True, exist_ok=True)

df = pd.read_csv(root / "outputs/fe_eos.csv")

CONVERSION = 160.21766208
A_REF = 2.8665

def birch_murnaghan(V, E0, V0, B0, Bp):

    eta = (V0 / V)**(2/3)

    return E0 + (9 * V0 * B0 / 16) * (
        (eta - 1)**3 * Bp
        + (eta - 1)**2 * (6 - 4 * eta)
    )

# Different fitting windows in Angstrom

windows = [0.04, 0.06, 0.08, 0.10, 0.12, 0.16]

results = []

for window in windows:

    subset = df[
        np.abs(df["a"] - A_REF) <= window
    ]

    V = subset["volume_per_atom"].to_numpy()
    E = subset["energy_per_atom"].to_numpy()

    if len(V) < 6:
        continue

    idx = np.argmin(E)

    p0 = [
        E[idx],
        V[idx],
        180 / CONVERSION,
        4.0
    ]

    params, covariance = curve_fit(
        birch_murnaghan,
        V,
        E,
        p0=p0,
        maxfev=50000
    )

    E0, V0, B0, Bp = params

    a0 = (2 * V0)**(1/3)

    B_GPa = B0 * CONVERSION

    predicted = birch_murnaghan(V, *params)

    rmse = np.sqrt(
        np.mean((E - predicted)**2)
    )

    results.append({
        "window_A": window,
        "data_points": len(V),
        "a0_A": a0,
        "E0_eV": E0,
        "B_GPa": B_GPa,
        "B_prime": Bp,
        "RMSE_eV": rmse
    })

results = pd.DataFrame(results)

print("\n========== EOS CONVERGENCE ==========\n")

print(results.to_string(index=False))

results.to_csv(
    root / "outputs/eos_convergence.csv",
    index=False
)

# Bulk modulus convergence

fig, ax = plt.subplots(figsize=(8, 6))

ax.plot(
    results["window_A"],
    results["B_GPa"],
    "o-",
    linewidth=2
)

ax.set_xlabel("Fitting window half-width (Angstrom)")
ax.set_ylabel("Bulk modulus (GPa)")
ax.set_title("Bulk Modulus Convergence")

ax.grid(alpha=0.25)

fig.tight_layout()

fig.savefig(
    figure_dir / "bulk_modulus_convergence.png",
    dpi=300
)

plt.show()

# Lattice constant convergence

fig, ax = plt.subplots(figsize=(8, 6))

ax.plot(
    results["window_A"],
    results["a0_A"],
    "o-"
)

ax.axhline(
    A_REF,
    linestyle="--",
    label="Initial reference"
)

ax.set_xlabel("Fitting window half-width (Angstrom)")
ax.set_ylabel("Equilibrium lattice constant (Angstrom)")
ax.set_title("Lattice Constant Convergence")

ax.legend()
ax.grid(alpha=0.25)

fig.tight_layout()

fig.savefig(
    figure_dir / "lattice_convergence.png",
    dpi=300
)

plt.show()
