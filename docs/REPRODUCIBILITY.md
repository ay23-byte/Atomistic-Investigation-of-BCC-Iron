# Reproduction guide

Run all commands from the repository root. Existing numerical data are included so most Python analyses can run without executing LAMMPS. For a fresh run install a compatible LAMMPS version (the saved logs report 30 Sep 2026 Update 2) with EAM support. Python dependencies record the original environment; exact installation compatibility has not been independently checked.

## Python setup

```bash
python -m venv .venv
# Linux/macOS
source .venv/bin/activate
# Windows PowerShell: .\.venv\Scripts\Activate.ps1
python -m pip install -r requirements.txt
```

## Fresh simulations

These commands write to the tracked outputs directory; run in a separate clone if you need to preserve the original snapshot. Replace `lmp` with the executable on your system.

```bash
lmp -in inputs/01_bulk_fe.lmp -log outputs/01_bulk_fe.log
lmp -in inputs/02_bulk_fe_minimize.lmp -log outputs/02_bulk_fe.log
lmp -in inputs/03_bulk_fe_eos.lmp -log outputs/03_bulk_fe.log
lmp -in inputs/03c_bulk_modulus.lmp -log outputs/03c_bulk_modulus.log
lmp -in inputs/04_bulk_fe_rdf.lmp -log outputs/04_bulk_fe_rdf.log
lmp -in inputs/05_bulk_fe_elastic.lmp -log outputs/05_bulk_fe_elastic.log
lmp -in inputs/06_bulk_fe_thermal.lmp -log outputs/06_bulk_fe_thermal.log
lmp -in inputs/07_bulk_fe_vacancy.lmp
lmp -in inputs/08_bulk_fe_interstitial.lmp
```

Experiment 02 reads the data from 01. Vacancy and interstitial inputs write separate per-configuration logs. Fresh output requires the referenced potential file and the existing outputs directory. Check exit status and generated results at each step; these commands are a documented sequence, not a claim of successful independent simulation runs.

## Analysis

```bash
python analysis/03_eos_analysis.py
python analysis/03b_eos_convergence.py
python analysis/03c_bulk_modulus_analysis.py
python analysis/04_rdf_analysis.py
python analysis/05_elastic_analysis.py
python analysis/06_thermal_analysis.py
python analysis/07_vacancy_analysis.py
python analysis/08_interstitial_analysis.py
python analysis/08_crowdion_displacement_analysis.py
python analysis/09_radial_displacement_analysis.py
python analysis/10_directional_analysis.py --input outputs/09_radial_analysis --output outputs/10_directional_analysis
python analysis/11_atomic_strain_analysis.py --input outputs --output outputs/11_atomic_strain_analysis --size 10
```

On Linux/macOS use `MPLBACKEND=Agg` for noninteractive plotting if needed. On PowerShell set `$env:MPLBACKEND = "Agg"`. The crowdion histogram analysis consumes the existing histogram text file; its original export procedure is not documented. The strain analysis imports LAMMPS dumps with OVITO and fits local deformation gradients with NumPy.

## Experiment 06 validation

The original temperature-dependent RDF outputs contained only headers. The input now requests five non-overlapping 10 ps blocks (100 samples per block, every 100 steps), at steps 40000–80000 inclusive, matching the analysis. This correction has **not** yet been verified by a fresh LAMMPS run. Run in a separate clone to preserve the original thermal data.

```bash
lmp -in inputs/06_bulk_fe_thermal.lmp -log outputs/06_bulk_fe_thermal.log
python analysis/06_thermal_analysis.py
python analysis/06b_thermal_validation.py --strict
python -m unittest discover -s tests -v
```

The validator checks the 501 recorded rows and discards the initial production boundary, leaving 500 samples per temperature. It checks volume/lattice and energy identities, compares first and second halves, estimates autocorrelation-based effective sample size and evaluates block SEM at 1, 2.5, 5 and 10 ps. The thresholds (ESS below 50, half-shift above 2.5 estimated standard errors, 10/5 ps SEM ratio outside 2/3–1.5) are exploratory diagnostics, not proof of equilibrium or formal significance tests. RDF validation requires five complete 400-bin blocks, a common radial grid, finite nonnegative values and monotonic coordination. Strict mode exits nonzero for incomplete evidence.

Baseline evidence from the saved data: all ten temperature series have the expected samples and consistent quantities; 7 of 80 property series flag block-size sensitivity; no series crosses the ESS or half-shift thresholds. All ten RDF outputs are absent. See [validation summary](../outputs/06_validation/validation_summary.json), [statistics](../outputs/06_validation/thermal_statistical_diagnostics.csv) and [RDF status](../outputs/06_validation/rdf_validation.csv).

To establish stronger convergence, repeat with independent velocity seeds; extend equilibration and production and compare means and uncertainty across runs. For longer trajectories adapt the validator's baseline cadence/expected steps explicitly rather than treating the original 50 ps checks as universal. Compare results for larger supercells as appropriate. Thermal expansion derivative uncertainty and literature benchmarks remain separate tasks. A passing baseline diagnostic alone is not publication-grade thermodynamic validation.

## Data retention

The cleanup removes the root transient log, ten header-only RDF placeholders and ten large generated thermal trajectories from the active tree. The original data are recoverable at [the pre-cleanup commit](https://github.com/ay23-byte/Atomistic-Investigation-of-BCC-Iron/tree/d3943b20386931c385b1e4dba1db5b8c64fb281c). Thermodynamic time series, final configurations, defect dumps and per-run logs remain tracked. Re-running 06 generates thermal trajectories locally, which are ignored by Git. No history was rewritten.

The analysis outputs and plots reflect the original saved simulations, except when explicitly regenerated. LAMMPS logs and files may contain machine-specific provenance; do not assume the original paths are required for reproduction. Potential source and license metadata must be verified before redistribution.
