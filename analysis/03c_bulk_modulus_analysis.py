
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

from pathlib import Path

# Project directory

root = Path(__file__).resolve().parents[1]
figure_dir = root / "figures" / "03_equation_of_state"
figure_dir.mkdir(parents=True, exist_ok=True)

# Unit conversion constants

EV_A3_TO_GPA = 160.21766208
BAR_TO_GPA = 1e-4

# Load simulation results

df = pd.read_csv(
    root / "outputs/fe_bulk_modulus_fd.csv"
)

# Check the equilibrium configuration

zero = df[np.isclose(df["strain"], 0.0)]

if len(zero) != 1:
    raise ValueError("Expected one reference configuration")

V0 = zero["volume_per_atom"].iloc[0]
E0 = zero["energy_per_atom"].iloc[0]
P0 = zero["pressure"].iloc[0]

# Positive volumetric perturbations

strains = sorted(
    df.loc[df["strain"] > 0, "strain"].unique()
)

results = []

for strain in strains:

    plus = df[
        np.isclose(df["strain"], strain)
    ]

    minus = df[
        np.isclose(df["strain"], -strain)
    ]

    if len(plus) != 1 or len(minus) != 1:
        raise ValueError(f"Missing strain pair: {strain}")

    V_plus = plus["volume_per_atom"].iloc[0]
    V_minus = minus["volume_per_atom"].iloc[0]

    E_plus = plus["energy_per_atom"].iloc[0]
    E_minus = minus["energy_per_atom"].iloc[0]

    P_plus = plus["pressure"].iloc[0]
    P_minus = minus["pressure"].iloc[0]

    # Volume perturbation

    h = (V_plus - V_minus) / 2

    if not np.isclose(
        (V_plus + V_minus) / 2,
        V0,
        rtol=1e-10,
        atol=1e-10
    ):
        raise ValueError("Volume perturbations are not symmetric")

    # Method A: Pressure derivative

    dP_dV = (P_plus - P_minus) / (2 * h)

    B_pressure = -V0 * dP_dV * BAR_TO_GPA

    # Method B: Energy curvature

    d2E_dV2 = (
        E_plus - 2 * E0 + E_minus
    ) / h**2

    B_energy = (
        V0 * d2E_dV2 * EV_A3_TO_GPA
    )

    # Relative difference between methods

    difference = (
        abs(B_pressure - B_energy)
        / abs(B_pressure)
        * 100
    )

    results.append({
        "strain_percent": strain * 100,
        "delta_V": h,
        "B_pressure_GPa": B_pressure,
        "B_energy_GPa": B_energy,
        "difference_percent": difference
    })

# Convert results to DataFrame

results = pd.DataFrame(results)

print("\n===== REFERENCE CONFIGURATION =====")

print(f"Volume: {V0:.10f} A^3/atom")
print(f"Energy: {E0:.12f} eV/atom")
print(f"Pressure: {P0:.8f} bar")

print("\n===== BULK MODULUS VALIDATION =====\n")

print(
    results.to_string(
        index=False,
        float_format=lambda x: f"{x:.8f}"
    )
)

# Save results

results.to_csv(
    root / "outputs/bulk_modulus_validation.csv",
    index=False
)

# Figure 1: Convergence of both methods

fig, ax = plt.subplots(figsize=(8, 6))

ax.plot(
    results["strain_percent"],
    results["B_pressure_GPa"],
    "o-",
    label="Pressure derivative"
)

ax.plot(
    results["strain_percent"],
    results["B_energy_GPa"],
    "s--",
    label="Energy curvature"
)

ax.set_xscale("log")

ax.set_xlabel("Volumetric perturbation (%)")
ax.set_ylabel("Bulk modulus (GPa)")

ax.set_title("Independent Bulk Modulus Validation")

ax.legend()
ax.grid(alpha=0.25)

fig.tight_layout()

fig.savefig(
    figure_dir / "bulk_modulus_independent.png",
    dpi=300
)

fig.savefig(
    figure_dir / "bulk_modulus_independent.pdf"
)

plt.show()

# Figure 2: Difference between methods

fig, ax = plt.subplots(figsize=(8, 6))

ax.plot(
    results["strain_percent"],
    results["difference_percent"],
    "o-"
)

ax.set_xscale("log")

ax.set_xlabel("Volumetric perturbation (%)")
ax.set_ylabel("Relative difference (%)")

ax.set_title("Agreement Between Numerical Methods")

ax.grid(alpha=0.25)

fig.tight_layout()

fig.savefig(
    figure_dir / "bulk_modulus_method_error.png",
    dpi=300
)

plt.show()
