# LSD_vs_FEP_imaging

Analysis code for:

**Reconsidering the Psychotomimetic Properties of LSD: Connectome-Based Classification Reveals Partial Overlap with First Episode Psychosis**
Dourron et al.

Connectome-based classification (PLS-DA) of LSD vs placebo and first-episode psychosis (FEP) vs healthy controls, with cross-application of classifiers between datasets. Written in MATLAB.

## Repository structure

| Folder | Contents |
|---|---|
| `shared_functions/` | PLS-DA, d′/criterion c, residualization, z-scoring, FDR helpers |
| `01_connectomes/` | Parcellation, edge construction, network-interaction indexing |
| `02_within_dataset_classification/` | FEP-HC and LSD-placebo classifiers with permutation testing |
| `03_univariate/` | Univariate connectivity comparisons |
| `04_cross_application/` | Transfer of classifiers between datasets |
| `05_symptoms/` | Relationship to PANSS / YMRS in FEP |
| `figures_tables/` | Scripts producing manuscript figures and tables |

Folders are numbered in the order the analyses are run.

## Data

No participant data is included in this repository.
