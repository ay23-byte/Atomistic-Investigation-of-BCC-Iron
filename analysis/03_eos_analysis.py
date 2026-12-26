
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

from scipy.optimize import curve_fit
from pathlib import Path

# Load simulation data

root = Path(__file__).resolve().parents[1]
figure_dir = root / "figures" / "03_equation_of_state"
figure_dir.mkdir(parents=True, exist_ok=True)

df = pd.read_csv(root / "outputs/fe_eos.csv")

a = df["a"].to_numpy()
V = df["volume_per_atom"].to_numpy()
E = df["energy_per_atom"].to_numpy()
P = df["pressure"].to_numpy()

# Birch-Murnaghan equation of state

def birch_murnaghan(V, E0, V0, B0, Bp):

    eta = (V0 / V)**(2/3)

    return E0 + (9 * V0 * B0 / 16) * (
        (eta - 1)**3 * Bp
        + (eta - 1)**2 * (6 - 4 * eta)
    )

# Initial parameter estimates

idx = np.argmin(E)

p0 = [
    E[idx],
    V[idx],
    170 / 160.21766208,
    4.0
]

# Fit equation of state

params, covariance = curve_fit(
    birch_murnaghan,
    V,
    E,
    p0=p0,
    maxfev=20000
)

E0, V0, B0, Bp = params

a0 = (2 * V0)**(1/3)

B_GPa = B0 * 160.21766208

# Fit quality

E_pred = birch_murnaghan(V, *params)

rmse = np.sqrt(np.mean((E - E_pred)**2))

print("\n========== EOS RESULTS ==========")
print(f"Equilibrium lattice constant: {a0:.6f} A")
print(f"Equilibrium volume: {V0:.6f} A^3/atom")
print(f"Equilibrium energy: {E0:.6f} eV/atom")
print(f"Bulk modulus: {B_GPa:.4f} GPa")
print(f"Pressure derivative: {Bp:.4f}")
print(f"Fit RMSE: {rmse:.8f} eV/atom")

# Smooth fitted curve

a_fit = np.linspace(a.min(), a.max(), 500)
V_fit = a_fit**3 / 2
E_fit = birch_murnaghan(V_fit, *params)

# Publication-quality plotting

plt.rcParams.update({
    "font.size": 12,
    "axes.linewidth": 1.2,
    "figure.dpi": 150
})

fig, ax = plt.subplots(figsize=(8, 6))

ax.scatter(a, E, color="black",
           label="LAMMPS data", s=25)

ax.plot(a_fit, E_fit, color="royalblue",
        label="Birch-Murnaghan fit")

ax.axvline(a0, color="red", linestyle="--",
           label=f"Equilibrium: {a0:.4f} A")

ax.set_xlabel("Lattice constant (Angstrom)")
ax.set_ylabel("Energy per atom (eV)")
ax.set_title("Equation of State of BCC Iron")

ax.legend()
ax.grid(alpha=0.2)

fig.tight_layout()

fig.savefig(
    figure_dir / "fe_energy_vs_lattice.png",
    dpi=300
)

fig.savefig(
    figure_dir / "fe_energy_vs_lattice.pdf"
)

plt.show()

# Pressure versus lattice constant

fig, ax = plt.subplots(figsize=(8, 6))

ax.plot(a, P / 10000, "o-")

ax.axhline(0, color="black", linestyle="--")
ax.axvline(a0, color="red", linestyle="--")

ax.set_xlabel("Lattice constant (Angstrom)")
ax.set_ylabel("Pressure (GPa)")
ax.set_title("Pressure vs Lattice Constant")

ax.grid(alpha=0.2)

fig.tight_layout()

fig.savefig(
    figure_dir / "fe_pressure_vs_lattice.png",
    dpi=300
)

plt.show()
