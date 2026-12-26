
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
OUTPUT = ROOT / "outputs"
FIGURES = ROOT / "figures" / "08_interstitial"

FIGURES.mkdir(parents=True, exist_ok=True)

data = np.loadtxt(
    OUTPUT / "08_crowdion111_displacement_histogram.txt"
)

d = data[:, 0]
counts = data[:, 1]
total = counts.sum()
width = np.median(np.diff(d))

plt.rcParams.update({
    "font.family": "serif",
    "font.size": 12,
    "axes.labelsize": 13,
    "figure.dpi": 150
})

def save_graph(name):
    plt.tight_layout()
    plt.savefig(FIGURES / f"{name}.pdf")
    plt.savefig(FIGURES / f"{name}.png", dpi=600)
    plt.close()

# Graph 1: Linear histogram
plt.figure(figsize=(8, 5))
plt.bar(d, counts, width=width * 0.9,
        edgecolor="black")
plt.xlabel("Displacement magnitude (Å)")
plt.ylabel("Number of atoms")
plt.title("Atomic displacement distribution")
plt.xlim(0, 1)
save_graph("08_crowdion_displacement_linear")

# Graph 2: Logarithmic histogram
mask = counts > 0

plt.figure(figsize=(8, 5))
plt.bar(d[mask], counts[mask],
        width=width * 0.9,
        edgecolor="black")
plt.yscale("log")
plt.xlabel("Displacement magnitude (Å)")
plt.ylabel("Number of atoms (log scale)")
plt.title("Crowdion displacement distribution")
plt.xlim(0, 1)
save_graph("08_crowdion_displacement_log")

# Graph 3: Cumulative displaced atom count
thresholds = np.arange(len(d) + 1) * width

cumulative = np.append(
    np.cumsum(counts[::-1])[::-1], 0
)

plt.figure(figsize=(8, 5))
plt.step(thresholds, cumulative, where="post")
plt.scatter(thresholds, cumulative, s=15)
plt.xlabel("Displacement threshold (Å)")
plt.ylabel("Number of atoms above threshold")
plt.title("Cumulative displacement distribution")
plt.xlim(0, 1)
plt.grid(alpha=0.25)
save_graph("08_crowdion_displacement_cumulative")

# Graph 4: Cumulative percentage
plt.figure(figsize=(8, 5))
plt.step(thresholds, cumulative / total * 100,
         where="post")
plt.xlabel("Displacement threshold (Å)")
plt.ylabel("Displaced atoms (%)")
plt.title("Percentage of displaced atoms")
plt.xlim(0, 1)
plt.grid(alpha=0.25)
save_graph("08_crowdion_displacement_percentage")

print("\nCROWDION DISPLACEMENT ANALYSIS")
print("=" * 50)
print(f"Total analyzed atoms: {total:.0f}")

for threshold, count in zip(thresholds, cumulative):
    print(
        f"Threshold >= {threshold:.2f} Å: "
        f"{count:.0f} atoms "
        f"({100 * count / total:.2f}%)"
    )

print(f"\nGraphs saved in: {FIGURES}")
