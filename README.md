# Atomistic Investigation of BCC Iron

An undergraduate computational materials science project investigating the structural, elastic, thermal and point-defect properties of body-centered cubic (BCC) iron using classical atomistic simulations in LAMMPS and numerical post-processing in Python.

The repository contains numbered simulation inputs, analysis scripts, original numerical datasets, atomic configurations and research figures. The results below are **model predictions from the included calculations**, not experimental measurements or a peer-reviewed publication.

## Selected results

| Property | Result | Method / source |
| --- | ---: | --- |
| Equilibrium lattice parameter | 2.865695 Å | Full-range Birch–Murnaghan EOS fit |
| Equilibrium volume | 11.766841 Å³/atom | EOS fit |
| Equilibrium energy | −4.280553 eV/atom | EOS fit |
| Bulk modulus (full EOS fit) | 183.23 GPa | EOS fit across 2.70–3.04 Å |
| Bulk modulus (local energy curvature) | 178.26 GPa | [Finite-difference validation](outputs/bulk_modulus_validation.csv), 0.05% volume perturbation |
| Elastic constants C11, C12, C44 | 241.11, 146.85, 114.04 GPa | [Finite-strain stress analysis](outputs/elastic_properties.csv) |
| Bulk modulus (elastic constants) | 178.27 GPa | (C11 + 2C12)/3 |
| Young's modulus (Hill aggregate) | 208.79 GPa | [Elastic properties](outputs/elastic_properties.csv) |
| Relaxed monovacancy formation energy | 1.855039 eV | [16×16×16 cell convergence](outputs/07_vacancy_processed.csv) |
| Lattice parameter, 100 to 1000 K | 2.870569 → 2.906533 Å | [NPT thermal averages](outputs/thermal_properties.csv) |

The global EOS estimate is sensitive to the fit window; near-equilibrium finite differences and the elastic constants yield closely matching bulk moduli. This difference is retained rather than reporting a single value as uniquely validated. The full-range fit was recomputed from [fe_eos.csv](outputs/fe_eos.csv) with the included fitting model.

## Research workflow and selected figures

### Bulk structure, equation of state and elasticity

The BCC simulation workflow builds a periodic crystal, minimizes its energy, evaluates an energy–volume sweep, checks the first coordination shells against ideal BCC geometry, and calculates elastic response to normal and shear strain. The static RDF recovers coordination numbers of 8 and 6 for the first two neighbor shells.

| Equation of state | Static radial distribution function |
| --- | --- |
| ![Energy versus lattice constant](figures/03_equation_of_state/fe_energy_vs_lattice.png) | ![Static RDF](figures/04_structure/bulk_fe_rdf.png) |

| Independent bulk-modulus calculation | Cubic elastic constants |
| --- | --- |
| ![Bulk modulus convergence](figures/03_equation_of_state/bulk_modulus_independent.png) | ![Elastic constants](figures/05_elasticity/elastic_constants.png) |

### Thermal response

NPT simulations of a 2,000-atom periodic cell cover 100–1000 K in 100 K steps, using a 1 fs timestep, 30 ps equilibration and 50 ps production. The analysis reports temperature, pressure, lattice parameter, volume, density, energy and estimated thermal expansion. Block-based standard errors are preliminary; block-size and run-length sensitivity still need validation. Temperature-dependent RDF is **pending**: the original RDF outputs contain headers but no valid blocks. The input sampling cadence has been corrected, but a fresh LAMMPS run is required. The [baseline validation report](outputs/06_validation/validation_summary.json) checks all ten saved time series, with seven of 80 property series flagged for block-SEM sensitivity.

| Lattice parameter versus temperature | Linear thermal expansion |
| --- | --- |
| ![Thermal lattice](figures/06_thermal/thermal_lattice.png) | ![Thermal expansion](figures/06_thermal/thermal_expansion_coefficient.png) |

### Point defects and local distortion

Vacancy formation energies are evaluated for supercells with 128–8,192 perfect-crystal atoms. Self-interstitial calculations compare six initial configurations (tetrahedral, octahedral, three dumbbell orientations and a crowdion-like configuration) over five cell sizes.

In the largest tested cell, relaxed interstitial formation energies range from 4.312 to 4.386 eV for the initial configurations considered. These labels describe initial geometries, not proof that the relaxed structures retain their original identities. See the [ranking](outputs/08_interstitial_ranking.csv) and [processed table](outputs/08_interstitial_processed.csv).

Displacement analysis compares matching atom IDs using periodic minimum-image displacements. For the 2,000 matched reference atoms, the squared displacement fraction projected onto [111] is approximately 0.982 for the initially [111] dumbbell and 0.981 for the crowdion-like configuration. Local strain is estimated by fitting deformation gradients to reference neighbors and varying the neighbor cutoff.

| Radial distortion | Directional anisotropy |
| --- | --- |
| ![Radial displacement](outputs/09_radial_analysis/01_radial_displacement.png) | ![Directional anisotropy](outputs/10_directional_analysis/anisotropy.png) |

| Local shear strain | Cutoff sensitivity |
| --- | --- |
| ![Local shear strain](outputs/11_atomic_strain_analysis/Shear_Strain_radial.png) | ![Cutoff sensitivity](outputs/11_atomic_strain_analysis/cutoff_sensitivity.png) |

## Experiments

| ID | Investigation | Source / results |
| --- | --- | --- |
| 01 | BCC crystal construction | [Input](inputs/01_bulk_fe.lmp) |
| 02 | Energy minimization | [Input](inputs/02_bulk_fe_minimize.lmp) |
| 03 | EOS and fit-window convergence | [Input](inputs/03_bulk_fe_eos.lmp) · [Convergence](outputs/eos_convergence.csv) |
| 03c | Independent bulk modulus | [Input](inputs/03c_bulk_modulus.lmp) · [Results](outputs/bulk_modulus_validation.csv) |
| 04 | Static RDF and coordination | [Input](inputs/04_bulk_fe_rdf.lmp) · [Validation](outputs/bulk_fe_rdf_validation.csv) |
| 05 | Finite-strain elasticity | [Input](inputs/05_bulk_fe_elastic.lmp) · [Results](outputs/elastic_properties.csv) |
| 06 | Temperature-dependent thermodynamics | [Input](inputs/06_bulk_fe_thermal.lmp) · [Results](outputs/thermal_properties.csv) |
| 07 | Vacancy formation and convergence | [Input](inputs/07_bulk_fe_vacancy.lmp) · [Results](outputs/07_vacancy_processed.csv) |
| 08 | Self-interstitial energetics | [Input](inputs/08_bulk_fe_interstitial.lmp) · [Ranking](outputs/08_interstitial_ranking.csv) |
| 09 | Radial displacement | [Analysis](analysis/09_radial_displacement_analysis.py) · [Summary](outputs/09_radial_analysis/radial_displacement_summary.csv) |
| 10 | Directional displacement | [Analysis](analysis/10_directional_analysis.py) · [Summary](outputs/10_directional_analysis/directional_summary.csv) |
| 11 | Local atomic strain | [Analysis](analysis/11_atomic_strain_analysis.py) · [Summary](outputs/11_atomic_strain_analysis/strain_summary.csv) |

## Repository layout

- [inputs/](inputs/) — Numbered LAMMPS input scripts.
- [analysis/](analysis/) — Python analysis and visualization scripts.
- [potentials/](potentials/) — Potential files from the original working project. Main input scripts reference `Fe_Mishin2006.eam.alloy` (EAM/alloy); confirm the original parameterization, source and redistribution terms before reuse.
- [outputs/](outputs/) — Original numerical data, logs and atomic structures; experiments 09–11 include their plots alongside their CSVs.
- [figures/](figures/) — Bulk and defect plots grouped by experiment; original standalone snapshots are in `visualizations/`.
- [docs/](docs/) — [Reproduction guide and limitations](docs/REPRODUCIBILITY.md).

## Reproduce the analysis

Clone the repository, create a Python environment, and install the dependencies in [requirements.txt](requirements.txt). Use a LAMMPS executable with EAM support for fresh simulations and OVITO for local strain analysis. Commands and sequencing are in the [reproduction guide](docs/REPRODUCIBILITY.md).

From the repository root, regenerate analysis plots using the saved datasets:

```bash
python analysis/03_eos_analysis.py
python analysis/05_elastic_analysis.py
python analysis/09_radial_displacement_analysis.py
python analysis/10_directional_analysis.py --input outputs/09_radial_analysis --output outputs/10_directional_analysis
```

## Limitations and ongoing validation

- EAM is a classical effective interaction model; the calculations do not constitute first-principles electronic-structure or explicit spin-dynamics simulations.
- Initial interstitial configurations require post-relaxation structural classification; an energy ordering alone does not establish the physical ground-state defect.
- Local displacement and strain refer to matched reference atoms and use the reference cell center as the defect center; results depend on center definition and neighbor cutoff.
- Thermal RDF, statistical convergence, independent literature comparison and uncertainty quantification remain open validation tasks.
- The repository contains existing research outputs; the full LAMMPS study has not been independently rerun during repository reorganization.

## Software and references

- [LAMMPS documentation](https://docs.lammps.org/) — molecular dynamics, EAM interactions and simulation commands.
- [OVITO documentation](https://www.ovito.org/docs/current/) — atomic structure visualization and data import/export.
- [NumPy](https://numpy.org/), [SciPy](https://scipy.org/), [pandas](https://pandas.pydata.org/) and [Matplotlib](https://matplotlib.org/) — analysis, fitting and plotting.

This is an ongoing educational research project maintained by [ay23-byte](https://github.com/ay23-byte). A publication-grade reference and potential provenance record remain to be completed.
