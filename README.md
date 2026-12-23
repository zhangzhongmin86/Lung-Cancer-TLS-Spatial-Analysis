# Lung-Cancer-TLS-Spatial-Analysis

Analysis code for the accompanying manuscript.

## Repository contents

- `R/main_figures/`: R script for Figure 1.
- `notebooks/main_figures/`: Python notebooks for Figure 3.
- `commune/`: COMMUNE workflow implementation.

## Main analysis index

| Analysis | Code |
| --- | --- |
| Atlas construction | `R/main_figures/figure1.R` |
| COMMUNE workflow | `commune/` |
| TLS identification | `notebooks/main_figures/figure3-Identifying_TLS.ipynb` |
| Regional grouping | `notebooks/main_figures/figure3-Regional_grouping.ipynb` |

## Data availability

Human spatial and multi-omic data are deposited in the National Genomics Data Center under BioProjects `PRJCA068416` and `PRJCA068638`. Associated OMIX accessions are `OMIX018434`, `OMIX018461`, `OMIX018469` and `OMIX018470`.

External immunotherapy datasets: `GSE243013`, `GSE169246`.

## Project paths

Set `TLS_PROJECT_ROOT` to the project directory. Input files are read from `data/`, and outputs are written to `results/`.

## License

See `commune/LICENSE`.
