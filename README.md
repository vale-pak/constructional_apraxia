# Open data – Constructional apraxia white matter morphospace analyses

This repository contains the data and code necessary to reproduce the main white matter morphospace and Bayesian modelling analyses associated with the study of constructional apraxia.

## Overview

The dataset includes:

1. the coordinates of the white matter morphospace used for projection and decoding analyses,
2. the trained UMAP model used to project new data into the existing morphospace,
3. the tract-level and parcel-level data used for constructional apraxia analyses,
4. scripts for data transformation, Gaussian Mixture Modelling (GMM), and Bayesian model comparison,
5. derived outputs including soft cluster assignments and model selection diagnostics.

Together, these files allow users to:
- project new behavioural/anatomical data into the previously defined white matter morphospace,
- inspect the Gaussian mixture structure of the morphospace,
- reproduce tract-based analyses related to constructional apraxia,
- reproduce Bayesian model comparison analyses.

## File description

### Morphospace coordinates and model

- **`00_2017_coordinates_wm_MOTparcels_2_names`**  
  Coordinate table for the white matter morphospace. This file contains the low-dimensional embedding coordinates of the meta-analytic terms projected into white matter space, together with their corresponding labels/names.

- **`00_2017_wm_3D_MOTparcels_2.sav`**  
  Serialized 3D UMAP model used to generate the white matter morphospace and to project new observations into the same space.

### Scripts

- **`00_transform_new_data_BCS.py`**  
  Python script used to transform new anatomical/behavioural data into the format required for projection into the existing white matter morphospace.

- **`GMM-BIC_BCS.py`**  
  Python script used to fit Gaussian Mixture Models to the white matter morphospace and compare solutions across different numbers of components using the Bayesian Information Criterion (BIC).

- **`CA_bayesian_models.R`**  
  R script used to fit and compare Bayesian models testing the contribution of white matter predictors to constructional apraxia.

### Constructional apraxia input data

- **`coordinates_newMOT_apraxiaLI.csv`**  
  Coordinates of the constructional apraxia-related projection in the white matter morphospace. This file is used for morphospace localisation and decoding analyses.

- **`datamatrix_bayes`**  
  Input data matrix used for Bayesian modelling. It includes behavioural, demographic, and anatomical predictors used in the model comparison analyses.

- **`parcel_LI_apraxia`**  
  Parcel-wise laterality index or parcel-level anatomical data associated with the constructional apraxia analyses.

### GMM outputs

- **`wm_gmm_det_bic_curve.png`**  
  Plot showing the BIC values across tested Gaussian mixture solutions. This figure is used to identify the optimal number of mixture components.

- **`wm_gmm_det_soft_assignments.csv`**  
  Table of soft assignment probabilities (posterior responsibilities) for each observation/term across Gaussian mixture components.

- **`wm_gmm_final_K18_model.joblib`**  
  Final Gaussian Mixture Model object with 18 components, selected as the optimal solution based on BIC.

## Software requirements

### Python
The Python scripts were developed for analyses involving:
- `numpy`
- `pandas`
- `scikit-learn`
- `joblib`
- `matplotlib`
- `pickle` / `joblib` loading utilities

### R
The Bayesian modelling script requires:
- `brms`
- `bridgesampling`
- `tidyverse` or base R utilities depending on local implementation

## General workflow

A typical workflow is as follows:

1. **Load the existing white matter morphospace**
   - use `00_2017_coordinates_wm_MOTparcels_2_names`
   - load the trained UMAP object in `00_2017_wm_3D_MOTparcels_2.sav`

2. **Project new data**
   - prepare new data using `00_transform_new_data_BCS.py`
   - project the new observations into the existing 3D white matter morphospace

3. **Model local density structure**
   - run `GMM-BIC_BCS.py`
   - inspect `wm_gmm_det_bic_curve.png`
   - use `wm_gmm_final_K18_model.joblib` as the selected GMM solution
   - inspect `wm_gmm_det_soft_assignments.csv` for posterior component membership

4. **Run constructional apraxia analyses**
   - use `coordinates_newMOT_apraxiaLI.csv`, `parcel_LI_apraxia`, and `datamatrix_bayes`
   - run `CA_bayesian_models.R` to fit and compare Bayesian models

## Notes

- The UMAP and GMM objects are provided to facilitate reproducibility and avoid discrepancies due to stochastic re-fitting.
- File names are preserved as used in the original analysis pipeline.

## Contact

For questions regarding the dataset, scripts, or reproducibility, please contact the corresponding author.
