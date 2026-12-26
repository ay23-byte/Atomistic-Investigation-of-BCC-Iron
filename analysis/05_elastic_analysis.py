
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

# ==========================================================
# Experiment 05: Elastic Constant Analysis
# ==========================================================

ROOT = Path(__file__).resolve().parents[1]

OUTPUTS = ROOT / "outputs"
FIGURES = ROOT / "figures" / "05_elasticity"

FIGURES.mkdir(parents=True, exist_ok=True)

B_REFERENCE = 178.265  # GPa

# ----------------------------------------------------------
# Read simulation data
# ----------------------------------------------------------

normal = pd.read_csv(
    OUTPUTS / "elastic_normal.csv"
).sort_values("strain")

shear = pd.read_csv(
    OUTPUTS / "elastic_shear.csv"
).sort_values("strain")

expected = np.array([
    -0.010, -0.005, -0.002, -0.001,
    0.0,
    0.001, 0.002, 0.005, 0.010
])

for name, data in [
    ("Normal", normal),
    ("Shear", shear)
]:
    if len(data) != len(expected):
        raise ValueError(f"{name}: incomplete strain data")

    if not np.allclose(data["strain"], expected):
        raise ValueError(f"{name}: unexpected strain values")

    if not np.isfinite(data.to_numpy()).all():
        raise ValueError(f"{name}: non-finite values")

# ----------------------------------------------------------
# Linear regression
# ----------------------------------------------------------

def fit_elastic(x, y):

    slope, intercept = np.polyfit(x, y, 1)

    prediction = slope * x + intercept

    residual = y - prediction

    rmse = np.sqrt(np.mean(residual**2))

    ss_res = np.sum(residual**2)
    ss_tot = np.sum((y - np.mean(y))**2)

    r2 = 1 - ss_res / ss_tot if ss_tot > 0 else np.nan

    return slope, intercept, rmse, r2


def calculate_constants(window):

    n = normal[
        np.abs(normal["strain"]) <= window + 1e-12
    ]

    s = shear[
        np.abs(shear["strain"]) <= window + 1e-12
    ]

    c11 = fit_elastic(
        n["strain"].to_numpy(),
        n["sxx"].to_numpy()
    )

    c12 = fit_elastic(
        n["strain"].to_numpy(),
        ((n["syy"] + n["szz"]) / 2).to_numpy()
    )

    c44 = fit_elastic(
        s["strain"].to_numpy(),
        s["sxy"].to_numpy()
    )

    C11 = c11[0]
    C12 = c12[0]
    C44 = c44[0]

    B = (C11 + 2 * C12) / 3

    return {
        "strain_window": window,
        "C11_GPa": C11,
        "C12_GPa": C12,
        "C44_GPa": C44,
        "B_GPa": B,
        "R2_C11": c11[3],
        "R2_C12": c12[3],
        "R2_C44": c44[3]
    }

# ----------------------------------------------------------
# Strain convergence
# ----------------------------------------------------------

windows = [
    0.001,
    0.002,
    0.005,
    0.010
]

convergence = pd.DataFrame([
    calculate_constants(w)
    for w in windows
])

convergence.to_csv(
    OUTPUTS / "elastic_convergence.csv",
    index=False
)

# Initial reference estimate: +/- 0.2% strain
# Confirm using convergence results

result = calculate_constants(0.002)

C11 = result["C11_GPa"]
C12 = result["C12_GPa"]
C44 = result["C44_GPa"]

B = result["B_GPa"]

# ----------------------------------------------------------
# Born mechanical stability criteria
# ----------------------------------------------------------

stable = (
    C11 - C12 > 0
    and C11 + 2 * C12 > 0
    and C44 > 0
)

if not stable:
    raise ValueError(
        "Mechanical stability criteria failed"
    )

# ----------------------------------------------------------
# Voigt-Reuss-Hill elastic properties
# ----------------------------------------------------------

G_V = (C11 - C12 + 3 * C44) / 5

G_R = (
    5 * (C11 - C12) * C44
    / (4 * C44 + 3 * (C11 - C12))
)

G = (G_V + G_R) / 2

E = 9 * B * G / (3 * B + G)

nu = (3 * B - 2 * G) / (2 * (3 * B + G))

A_Z = 2 * C44 / (C11 - C12)

pugh = B / G

cauchy = C12 - C44

error = 100 * abs(B - B_REFERENCE) / B_REFERENCE

# ----------------------------------------------------------
# Save final properties
# ----------------------------------------------------------

properties = {
    "C11_GPa": C11,
    "C12_GPa": C12,
    "C44_GPa": C44,
    "Bulk_modulus_GPa": B,
    "Voigt_shear_GPa": G_V,
    "Reuss_shear_GPa": G_R,
    "Hill_shear_GPa": G,
    "Young_modulus_GPa": E,
    "Poisson_ratio": nu,
    "Zener_anisotropy": A_Z,
    "Pugh_ratio": pugh,
    "Cauchy_pressure_GPa": cauchy,
    "Bulk_modulus_error_percent": error,
    "Mechanically_stable": stable
}

pd.DataFrame(
    properties.items(),
    columns=["Property", "Value"]
).to_csv(
    OUTPUTS / "elastic_properties.csv",
    index=False
)

# ----------------------------------------------------------
# Figure 1: Normal stress-strain response
# ----------------------------------------------------------

fig, ax = plt.subplots(figsize=(9, 6))

ax.plot(
    normal["strain"] * 100,
    normal["sxx"],
    "o-",
    label="Sigma xx"
)

ax.plot(
    normal["strain"] * 100,
    normal["syy"],
    "s--",
    label="Sigma yy"
)

ax.plot(
    normal["strain"] * 100,
    normal["szz"],
    "^:",
    label="Sigma zz"
)

ax.set_xlabel("Normal strain (%)")
ax.set_ylabel("Stress (GPa)")
ax.set_title("Normal Stress-Strain Response of BCC Iron")

ax.legend()
ax.grid(alpha=0.25)

fig.tight_layout()

fig.savefig(
    FIGURES / "elastic_normal_response.png",
    dpi=300
)

fig.savefig(
    FIGURES / "elastic_normal_response.pdf"
)

# ----------------------------------------------------------
# Figure 2: Shear stress-strain response
# ----------------------------------------------------------

fig, ax = plt.subplots(figsize=(9, 6))

ax.plot(
    shear["strain"] * 100,
    shear["sxy"],
    "o-",
    label="Shear stress"
)

ax.set_xlabel("Engineering shear strain (%)")
ax.set_ylabel("Shear stress (GPa)")
ax.set_title("Shear Stress-Strain Response of BCC Iron")

ax.legend()
ax.grid(alpha=0.25)

fig.tight_layout()

fig.savefig(
    FIGURES / "elastic_shear_response.png",
    dpi=300
)

# ----------------------------------------------------------
# Figure 3: Elastic constants
# ----------------------------------------------------------

fig, ax = plt.subplots(figsize=(8, 6))

bars = ax.bar(
    ["C11", "C12", "C44"],
    [C11, C12, C44]
)

ax.bar_label(bars, fmt="%.2f")

ax.set_ylabel("Elastic constant (GPa)")
ax.set_title("Independent Elastic Constants of BCC Iron")

ax.grid(axis="y", alpha=0.25)

fig.tight_layout()

fig.savefig(
    FIGURES / "elastic_constants.png",
    dpi=300
)

# ----------------------------------------------------------
# Figure 4: Strain convergence
# ----------------------------------------------------------

fig, ax = plt.subplots(figsize=(9, 6))

for column in [
    "C11_GPa",
    "C12_GPa",
    "C44_GPa"
]:

    ax.plot(
        convergence["strain_window"] * 100,
        convergence[column],
        "o-",
        label=column
    )

ax.set_xlabel("Strain window half-width (%)")
ax.set_ylabel("Elastic constant (GPa)")
ax.set_title("Elastic Constant Convergence")

ax.legend()
ax.grid(alpha=0.25)

fig.tight_layout()

fig.savefig(
    FIGURES / "elastic_convergence.png",
    dpi=300
)

# ----------------------------------------------------------
# Figure 5: Bulk modulus cross-validation
# ----------------------------------------------------------

fig, ax = plt.subplots(figsize=(8, 6))

ax.plot(
    convergence["strain_window"] * 100,
    convergence["B_GPa"],
    "o-",
    label="Elastic constants"
)

ax.axhline(
    B_REFERENCE,
    linestyle="--",
    label="Independent bulk modulus"
)

ax.set_xlabel("Strain window half-width (%)")
ax.set_ylabel("Bulk modulus (GPa)")
ax.set_title("Bulk Modulus Cross-Validation")

ax.legend()
ax.grid(alpha=0.25)

fig.tight_layout()

fig.savefig(
    FIGURES / "elastic_bulk_validation.png",
    dpi=300
)

# ----------------------------------------------------------
# Print final results
# ----------------------------------------------------------

print("\n========== ELASTIC CONSTANTS ==========")

print(f"C11 = {C11:.6f} GPa")
print(f"C12 = {C12:.6f} GPa")
print(f"C44 = {C44:.6f} GPa")

print("\n========== DERIVED PROPERTIES ==========")

print(f"Bulk modulus = {B:.6f} GPa")
print(f"Shear modulus = {G:.6f} GPa")
print(f"Young's modulus = {E:.6f} GPa")
print(f"Poisson's ratio = {nu:.6f}")
print(f"Zener anisotropy = {A_Z:.6f}")
print(f"Pugh ratio = {pugh:.6f}")
print(f"Cauchy pressure = {cauchy:.6f} GPa")

print("\n========== MECHANICAL STABILITY ==========")

print(f"C11 - C12 = {C11-C12:.6f} GPa")
print(f"C11 + 2C12 = {C11+2*C12:.6f} GPa")
print(f"C44 = {C44:.6f} GPa")

print("Mechanically stable:", stable)

print("\n========== BULK MODULUS VALIDATION ==========")

print(f"Previous result = {B_REFERENCE:.6f} GPa")
print(f"Elastic result = {B:.6f} GPa")
print(f"Relative difference = {error:.6f}%")

print("\n========== CONVERGENCE ==========")

print(convergence.to_string(index=False))

print("\nAnalysis completed. Review convergence before acceptance.")

plt.show()
