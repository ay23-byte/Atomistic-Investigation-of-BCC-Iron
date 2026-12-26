# Numerical results and simulation evidence

File names are retained to preserve input and analysis dependencies.

| Files / directory | Purpose |
| --- | --- |
| `bulk_fe_*`, `fe_eos.csv`, `eos_convergence.csv`, `fe_bulk_modulus_fd.csv`, `bulk_modulus_validation.csv` | Bulk structures, EOS and static RDF |
| `elastic_*.csv` | Stress–strain data and elastic properties |
| `thermal_*K.dat`, `thermal_properties.csv`, `fe_*K_final.*` | Thermal time series, summary and final configurations |
| `07_*` | Vacancy calculations, original logs, structures and processed results |
| `08_*` | Interstitial energies, logs, perfect/unrelaxed/relaxed structures and histogram |
| [09_radial_analysis/](09_radial_analysis/) | Matched-atom displacements, shell statistics and figures |
| [10_directional_analysis/](10_directional_analysis/) | Directional projections, shell statistics and figures |
| [11_atomic_strain_analysis/](11_atomic_strain_analysis/) | Local strain, cutoff sensitivity, CSVs and OVITO-compatible dumps |

See the [reproduction guide](../docs/REPRODUCIBILITY.md) for omitted generated trajectories and pending thermal RDF validation.
