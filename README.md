# LSD_vs_FEP_imaging

Analysis code for:

**Reconsidering the Psychotomimetic Properties of LSD: Connectome-Based Classification Reveals Partial Overlap with First Episode Psychosis**
Dourron et al.

Connectome-based classification (PLS-DA) of LSD vs placebo and first-episode psychosis (FEP) vs healthy controls, with cross-application of classifiers between datasets. Written in MATLAB.

## Repository structure

| Folder | Contents |
|---|---|
| `within_dataset_classification/FEP_HC/` | FEP vs HC classifiers: 100 × 10-fold CV, 1/2/3 components, 5,000 permutations, FDR |
| `within_dataset_classification/LSD_placebo/` | LSD vs placebo classifiers, with within-subject label swapping |
| `univariate/` | FEP > HC and LSD > placebo for the selected network-interactions (Table 2) |
| `cross_application/FEP_to_LSD/` | FEP-HC classifiers applied to LSD-placebo |
| `cross_application/LSD_to_FEP/` | LSD-placebo classifiers applied to FEP-HC (Table 3, Suppl. S5–S6) |
| `symptoms/` | PANSS / YMRS Spearman correlations and Welch's t-tests |

## Data

No participant data is included in this repository.
