from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

# Experiment 06: Thermal analysis of BCC iron
ROOT = Path(__file__).resolve().parents[1]
OUTPUTS = ROOT / 'outputs'
FIGURES = ROOT / "figures" / "06_thermal"
FIGURES.mkdir(parents=True, exist_ok=True)
TEMPERATURES = np.arange(100, 1001, 100)
COLUMNS = ['step', 'temperature', 'pressure', 'volume', 'density',
           'lattice', 'potential_energy', 'kinetic_energy', 'total_energy']
N_ATOMS = 2000
N_BLOCKS = 10
A_REFERENCE = 2.8665
EXPECTED_STEPS = np.arange(30000, 80001, 100)

# Statistical uncertainty: preliminary block-averaged SEM
def block_statistics(values, n_blocks=N_BLOCKS):
    values = np.asarray(values, dtype=float)
    blocks = np.array_split(values, n_blocks)
    block_means = np.array([np.mean(block) for block in blocks])
    return np.mean(values), np.std(block_means, ddof=1) / np.sqrt(n_blocks)

# Read and validate thermodynamic data
results = []
trajectories = {}
for target in TEMPERATURES:
    path = OUTPUTS / f'thermal_{target}K.dat'
    if not path.exists():
        raise FileNotFoundError(path)
    df = pd.read_csv(path, sep=r'\s+', comment='#', header=None)
    if df.shape[1] != len(COLUMNS):
        raise ValueError(f'{path}: expected {len(COLUMNS)} columns')
    df.columns = COLUMNS
    df = df.apply(pd.to_numeric, errors='raise')
    if not np.isfinite(df.to_numpy()).all():
        raise ValueError(f'Invalid data at {target} K')
    if not np.array_equal(df['step'].to_numpy(), EXPECTED_STEPS):
        raise ValueError(f'{target} K: expected 501 samples at steps 30000 to 80000, interval 100; received {len(df)} rows or incorrect timesteps')
    # Exclude initial production boundary, retaining 500 samples.
    df = df.iloc[1:].reset_index(drop=True)
    print(f'{target} K: Validation passed, {len(df)} production samples')
    trajectories[target] = df
    row = {'target_temperature': target}
    for col in COLUMNS[1:]:
        row[col], row[f'{col}_sem'] = block_statistics(df[col])
    results.append(row)

summary = pd.DataFrame(results)
T = summary['temperature'].to_numpy()
a = summary['lattice'].to_numpy()
V = summary['volume'].to_numpy()
if np.any(np.diff(T) <= 0) or np.any(a <= 0) or np.any(V <= 0):
    raise ValueError('Invalid temperature ordering, lattice constant or volume')
summary['alpha_linear'] = np.gradient(a, T, edge_order=2) / a
summary['alpha_volume'] = np.gradient(V, T, edge_order=2) / V
summary['expansion_percent'] = (a - A_REFERENCE) / A_REFERENCE * 100
summary.to_csv(OUTPUTS / 'thermal_properties.csv', index=False)

# Plotting helpers
def save_figure(fig, filename):
    fig.tight_layout()
    fig.savefig(FIGURES / f'{filename}.png', dpi=300)
    fig.savefig(FIGURES / f'{filename}.pdf')


def plot_property(column, ylabel, title, filename, scale=1.0, uncertainty=True):
    fig, ax = plt.subplots(figsize=(8, 6))
    x = summary['temperature']
    y = summary[column] * scale
    sem_col = f'{column}_sem'
    if uncertainty and sem_col in summary.columns:
        ax.errorbar(x, y, yerr=summary[sem_col] * scale, fmt='o-', capsize=4)
    else:
        ax.plot(x, y, 'o-')
    ax.set_xlabel('Temperature (K)')
    ax.set_ylabel(ylabel)
    ax.set_title(title)
    ax.grid(alpha=0.25)
    save_figure(fig, filename)

# Figures 1–5
plot_property('lattice', 'Lattice constant (Angstrom)', 'Thermal Expansion of BCC Iron', 'thermal_lattice')
plot_property('density', 'Density (g/cm^3)', 'Temperature-Dependent Density of BCC Iron', 'thermal_density')
plot_property('volume', 'Volume per atom (Angstrom^3)', 'Temperature-Dependent Atomic Volume', 'thermal_volume', scale=1/N_ATOMS)
plot_property('potential_energy', 'Potential energy (eV/atom)', 'Temperature-Dependent Potential Energy', 'thermal_energy')
plot_property('alpha_linear', 'Linear expansion coefficient (10^-6 K^-1)', 'Linear Thermal Expansion Coefficient', 'thermal_expansion_coefficient', scale=1e6, uncertainty=False)

# Figure 6: Production temperature stability
fig, ax = plt.subplots(figsize=(10, 6))
for target in [100, 300, 600, 1000]:
    df = trajectories[target]
    time = (df['step'] - 30000) * 0.001
    ax.plot(time, df['temperature'], label=f'{target} K', alpha=0.8)
ax.set_xlabel('Production time (ps)')
ax.set_ylabel('Instantaneous temperature (K)')
ax.set_title('Production Temperature Stability')
ax.legend()
ax.grid(alpha=0.25)
save_figure(fig, 'thermal_temperature_stability')

# Figure 7: Pressure stability (bar to GPa)
plot_property('pressure', 'Average pressure (GPa)', 'Average Pressure at Different Temperatures', 'thermal_pressure', scale=1e-4)

# Read and average five equal-duration production RDF blocks.
def read_rdf(path):
    with path.open() as file:
        lines = [line.split() for line in file if line.strip() and not line.lstrip().startswith('#')]
    i = 0
    steps, blocks = [], []
    while i < len(lines):
        if len(lines[i]) != 2:
            raise ValueError(f'{path}: invalid RDF block header')
        step, count = map(int, lines[i])
        i += 1
        if count != 400 or i + count > len(lines):
            raise ValueError(f'{path}: incomplete RDF block')
        block = np.array(lines[i:i+count], dtype=float)
        if block.shape != (400, 4) or not np.isfinite(block).all():
            raise ValueError(f'{path}: invalid RDF values')
        if not np.array_equal(block[:, 0], np.arange(1, 401)):
            raise ValueError(f'{path}: incorrect RDF indices')
        if blocks and not np.allclose(block[:, 1], blocks[0][:, 1]):
            raise ValueError(f'{path}: inconsistent radial grid')
        steps.append(step)
        blocks.append(block)
        i += count
    if steps != [40000, 50000, 60000, 70000, 80000]:
        raise ValueError(f'{path}: expected five RDF blocks, found steps {steps}')
    return np.mean(blocks, axis=0)

# Figure 8: RDF is optional until complete production data are available.
rdf_errors = []
rdfs = {}
for target in TEMPERATURES:
    try:
        rdfs[target] = read_rdf(OUTPUTS / f'rdf_{target}K.dat')
    except (OSError, ValueError) as exc:
        rdf_errors.append(str(exc))
if not rdf_errors:
    fig, ax = plt.subplots(figsize=(10, 6))
    for target in [100, 300, 600, 1000]:
        rdf = rdfs[target]
        ax.plot(rdf[:, 1], rdf[:, 2], label=f'{target} K')
    ax.set_xlabel('Radial distance (Angstrom)')
    ax.set_ylabel('Radial distribution function g(r)')
    ax.set_title('Temperature-Dependent RDF of BCC Iron')
    ax.legend()
    ax.grid(alpha=0.25)
    save_figure(fig, 'thermal_rdf')
else:
    print('RDF validation failed; figure 8 not regenerated:')
    for error in rdf_errors:
        print(error)

# Print summary
columns = ['target_temperature', 'temperature', 'pressure', 'lattice', 'density', 'potential_energy', 'alpha_linear']
print('\n========== THERMAL PROPERTIES ==========\n')
print('Pressure in bar; energies in eV/atom; alpha in K^-1')
print(summary[columns].to_string(index=False, float_format=lambda x: f'{x:.8g}'))
print('\n========== THERMAL EXPANSION ==========')
print(f'Lattice constant at 100 K: {a[0]:.6f} A')
print(f'Lattice constant at 1000 K: {a[-1]:.6f} A')
print(f'Expansion from 100 to 1000 K: {100*(a[-1]-a[0])/a[0]:.6f}%')
alpha_300 = summary.loc[summary['target_temperature'] == 300, 'alpha_linear'].iloc[0]
print(f'Alpha at 300 K: {alpha_300:.6e} K^-1')
print('\nThermodynamic analysis completed.')
print('RDF analysis pending.' if rdf_errors else 'Experiment 06 analysis completed.')
print('Block SEM estimates require block-size convergence checks.')
plt.show()
