
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

# ==========================================================
# EXPERIMENT 09: RADIAL DISPLACEMENT FIELD ANALYSIS
# ==========================================================

ROOT = Path(r"F:\Fe_Nanoparticle_Research")
INPUT = ROOT / "outputs"
OUTPUT = INPUT / "09_radial_analysis"
OUTPUT.mkdir(parents=True, exist_ok=True)

BIN_WIDTH = 1.0  # Angstrom

DEFECTS = {
    "Dumbbell <100>": "dumbbell100",
    "Dumbbell <111>": "dumbbell111",
    "Crowdion <111>": "crowdion111"
}

# None uses the center of the reference simulation cell.
# Replace with verified defect center coordinates if needed.
DEFECT_CENTERS = {
    "dumbbell100": None,
    "dumbbell111": None,
    "crowdion111": None
}

COLORS = {
    "Dumbbell <100>": "blue",
    "Dumbbell <111>": "red",
    "Crowdion <111>": "green"
}

plt.rcParams.update({
    "font.family": "serif",
    "font.size": 12,
    "axes.labelsize": 13,
    "axes.titlesize": 15,
    "figure.dpi": 150,
    "savefig.dpi": 300
})


# ==========================================================
# 1. READ LAMMPS DUMP FILE
# ==========================================================

def read_dump(filename):

    lines = filename.read_text().splitlines()

    # Read final frame if multiple frames exist
    frames = [
        i for i, line in enumerate(lines)
        if line.startswith("ITEM: TIMESTEP")
    ]

    if not frames:
        raise ValueError(f"No dump frames: {filename}")

    lines = lines[frames[-1]:]

    n_index = next(
        i for i, line in enumerate(lines)
        if line.startswith("ITEM: NUMBER OF ATOMS")
    )

    n_atoms = int(lines[n_index + 1])

    box_index = next(
        i for i, line in enumerate(lines)
        if line.startswith("ITEM: BOX BOUNDS")
    )

    box_rows = [
        list(map(float, lines[box_index + j].split()))
        for j in range(1, 4)
    ]

    if any(len(row) != 2 for row in box_rows):
        raise ValueError("This script requires an orthogonal box.")

    bounds = np.array(box_rows)
    lengths = bounds[:, 1] - bounds[:, 0]

    atom_index = next(
        i for i, line in enumerate(lines)
        if line.startswith("ITEM: ATOMS")
    )

    columns = lines[atom_index].split()[2:]

    data = [
        line.split()
        for line in lines[
            atom_index + 1:atom_index + 1 + n_atoms
        ]
    ]

    df = pd.DataFrame(data, columns=columns)
    df = df.apply(pd.to_numeric)

    if len(df) != n_atoms:
        raise ValueError("Incomplete atomic data.")

    if df["id"].duplicated().any():
        raise ValueError("Duplicate atom IDs.")

    if {"x", "y", "z"}.issubset(df.columns):
        pass

    elif {"xu", "yu", "zu"}.issubset(df.columns):
        df[["x", "y", "z"]] = df[["xu", "yu", "zu"]]

    elif {"xs", "ys", "zs"}.issubset(df.columns):
        df[["x", "y", "z"]] = (
            bounds[:, 0]
            + df[["xs", "ys", "zs"]].to_numpy() * lengths
        )

    else:
        raise ValueError("Position columns not found.")

    return df, bounds, lengths


# ==========================================================
# 2. MINIMUM IMAGE CONVENTION
# ==========================================================

def minimum_image(vector, lengths):

    return vector - lengths * np.rint(vector / lengths)


# ==========================================================
# 3. ANALYZE EACH DEFECT
# ==========================================================

results = {}
summary = []

for label, defect in DEFECTS.items():

    perfect_file = INPUT / f"08_perfect_{defect}_10.dump"
    relaxed_file = INPUT / f"08_relaxed_{defect}_10.dump"

    print(f"\nAnalyzing {label}")

    if not perfect_file.exists():
        raise FileNotFoundError(perfect_file)

    if not relaxed_file.exists():
        raise FileNotFoundError(relaxed_file)

    perfect, bounds, lengths = read_dump(perfect_file)
    relaxed, relaxed_bounds, relaxed_lengths = read_dump(relaxed_file)

    if not np.allclose(bounds, relaxed_bounds, atol=1e-5, rtol=0):
        raise ValueError(
            "Reference and relaxed cells differ. "
            "Affine mapping must be considered."
        )

    # Match atoms using particle identifiers
    merged = perfect[["id", "x", "y", "z"]].merge(
        relaxed[["id", "x", "y", "z"]],
        on="id",
        suffixes=("_ref", "_rel")
    )

    if len(perfect) != 2000 or len(relaxed) != 2001:
        raise ValueError("Unexpected atom counts.")

    if len(merged) != len(perfect):
        raise ValueError("Some reference atoms could not be matched.")

    ref = merged[
        ["x_ref", "y_ref", "z_ref"]
    ].to_numpy()

    rel = merged[
        ["x_rel", "y_rel", "z_rel"]
    ].to_numpy()

    # Calculate atomic displacement
    displacement = minimum_image(rel - ref, lengths)

    magnitude = np.linalg.norm(displacement, axis=1)

    # Defect center
    center = DEFECT_CENTERS[defect]

    if center is None:
        center = bounds.mean(axis=1)

    center = np.asarray(center, dtype=float)

    # Distance using reference lattice positions
    radial_vector = minimum_image(ref - center, lengths)

    distance = np.linalg.norm(radial_vector, axis=1)

    # Radial and tangential displacement components
    radial_unit = np.divide(
        radial_vector,
        distance[:, None],
        out=np.zeros_like(radial_vector),
        where=distance[:, None] > 1e-10
    )

    radial_displacement = np.sum(
        displacement * radial_unit,
        axis=1
    )

    tangential_displacement = np.sqrt(
        np.maximum(
            magnitude**2 - radial_displacement**2,
            0
        )
    )

    # Direction is undefined exactly at the center
    radial_displacement[distance <= 1e-10] = np.nan
    tangential_displacement[distance <= 1e-10] = np.nan

    df = pd.DataFrame({
        "Atom_ID": merged["id"],
        "Distance_A": distance,
        "Displacement_X_A": displacement[:, 0],
        "Displacement_Y_A": displacement[:, 1],
        "Displacement_Z_A": displacement[:, 2],
        "Displacement_A": magnitude,
        "Radial_Displacement_A": radial_displacement,
        "Tangential_Displacement_A": tangential_displacement
    })

    df = df.sort_values("Distance_A")

    df.to_csv(
        OUTPUT / f"{defect}_atomic_displacement.csv",
        index=False
    )

    # ======================================================
    # 4. RADIAL SHELL ANALYSIS
    # ======================================================

    # Limit shell analysis to the inscribed sphere
    r_max = np.min(lengths) / 2

    bins = np.arange(
        0, r_max + 1e-10, BIN_WIDTH
    )

    if bins[-1] < r_max - 1e-10:
        bins = np.append(bins, r_max)

    shell_data = []

    for low, high in zip(bins[:-1], bins[1:]):

        shell = df[
            (df["Distance_A"] >= low)
            & (df["Distance_A"] < high)
        ]

        if shell.empty:
            continue

        u = shell["Displacement_A"].to_numpy()

        shell_data.append({
            "Radius_A": (low + high) / 2,
            "Shell_Start_A": low,
            "Shell_End_A": high,
            "Atom_Count": len(shell),
            "Mean_Displacement_A": np.mean(u),
            "Max_Displacement_A": np.max(u),
            "RMS_Displacement_A": np.sqrt(np.mean(u**2)),
            "Std_Displacement_A": np.std(u)
        })

    shells = pd.DataFrame(shell_data)

    shells.to_csv(
        OUTPUT / f"{defect}_radial_shells.csv",
        index=False
    )

    results[label] = (df, shells)

    affected = df[df["Displacement_A"] >= 0.05]

    distortion_radius = (
        affected["Distance_A"].max()
        if not affected.empty else np.nan
    )

    summary.append({
        "Defect": label,
        "Matched_Atoms": len(df),
        "Maximum_Displacement_A": np.max(magnitude),
        "Mean_Displacement_A": np.mean(magnitude),
        "RMS_Displacement_A": np.sqrt(np.mean(magnitude**2)),
        "Atoms_Above_0.05_A": np.sum(magnitude >= 0.05),
        "Atoms_Above_0.1_A": np.sum(magnitude >= 0.1),
        "Atoms_Above_0.5_A": np.sum(magnitude >= 0.5),
        "Atoms_Above_0.9_A": np.sum(magnitude >= 0.9),
        "Distortion_Radius_0.05_A": distortion_radius
    })

    print("Matched atoms:", len(df))
    print("Defect center:", center)
    print("Maximum displacement:", np.max(magnitude))
    print("Atoms >= 0.05 A:", np.sum(magnitude >= 0.05))
    print("Distortion radius:", distortion_radius)


# ==========================================================
# 5. FIGURE 1: ATOMIC DISPLACEMENT SCATTER PLOT
# ==========================================================

fig, ax = plt.subplots(figsize=(9, 6))

for label, (df, shells) in results.items():

    ax.scatter(
        df["Distance_A"],
        df["Displacement_A"],
        s=12,
        alpha=0.45,
        color=COLORS[label],
        label=label
    )

ax.set_xlabel("Distance from defect center (Å)")
ax.set_ylabel("Atomic displacement (Å)")
ax.set_title("Radial atomic displacement field")
ax.legend()
ax.grid(alpha=0.2)

fig.tight_layout()
fig.savefig(OUTPUT / "01_radial_displacement.png")
fig.savefig(OUTPUT / "01_radial_displacement.pdf")
plt.close(fig)


# ==========================================================
# 6. FIGURES 2-4: RADIAL SHELL STATISTICS
# ==========================================================

plot_settings = [
    (
        "Mean_Displacement_A",
        "Mean displacement (Å)",
        "Mean radial-shell displacement",
        "02_mean_displacement"
    ),
    (
        "Max_Displacement_A",
        "Maximum displacement (Å)",
        "Maximum radial-shell displacement",
        "03_maximum_displacement"
    ),
    (
        "RMS_Displacement_A",
        "RMS displacement (Å)",
        "RMS radial-shell displacement",
        "04_rms_displacement"
    )
]

for column, ylabel, title, filename in plot_settings:

    fig, ax = plt.subplots(figsize=(9, 6))

    for label, (df, shells) in results.items():

        ax.plot(
            shells["Radius_A"],
            shells[column],
            marker="o",
            linewidth=1.8,
            color=COLORS[label],
            label=label
        )

    ax.set_xlabel("Radial distance (Å)")
    ax.set_ylabel(ylabel)
    ax.set_title(title)
    ax.legend()
    ax.grid(alpha=0.2)

    fig.tight_layout()
    fig.savefig(OUTPUT / f"{filename}.png")
    fig.savefig(OUTPUT / f"{filename}.pdf")
    plt.close(fig)


# ==========================================================
# 7. FIGURE 5: LOGARITHMIC DISPLACEMENT
# ==========================================================

fig, ax = plt.subplots(figsize=(9, 6))

for label, (df, shells) in results.items():

    valid = df["Displacement_A"] > 0

    ax.scatter(
        df.loc[valid, "Distance_A"],
        df.loc[valid, "Displacement_A"],
        s=10,
        alpha=0.45,
        color=COLORS[label],
        label=label
    )

ax.set_yscale("log")
ax.set_xlabel("Distance from defect center (Å)")
ax.set_ylabel("Atomic displacement (Å)")
ax.set_title("Logarithmic radial displacement field")
ax.legend()
ax.grid(alpha=0.2, which="both")

fig.tight_layout()
fig.savefig(OUTPUT / "05_log_displacement.png")
fig.savefig(OUTPUT / "05_log_displacement.pdf")
plt.close(fig)


# ==========================================================
# 8. SAVE FINAL SUMMARY
# ==========================================================

summary_df = pd.DataFrame(summary)

summary_df.to_csv(
    OUTPUT / "radial_displacement_summary.csv",
    index=False
)

print("\n" + "=" * 70)
print("FINAL RADIAL DISPLACEMENT SUMMARY")
print("=" * 70)

print(summary_df.to_string(index=False))

print("\nAnalysis completed.")
print("Results saved in:", OUTPUT)
