# UK-Biobank-WMH-and-Structural-Covariance-Project
This repository contains R code used in Guocheng Jiang's first-author manuscript entitled **"Common vascular white matter lesions associate with heterogeneous grey matter network alterations"**.
The study investigates alterations in grey matter structural organisation associated with varying degrees of white matter hyperintensity (WMH) burden relative to age-expected levels. The analytical framework integrates structural covariance network (SCN) analysis with bivariate latent change score (BLCS) modelling to characterise global, regional and longitudinal associations between WMH burden and grey matter morphology. The scripts are shared to facilitate methodological transparency, reproducibility and the application of the analytical framework to other neuroimaging datasets. Researchers who use or adapt the scripts are encouraged to cite the associated manuscript once it becomes available.

# Project 1: Structural Covariance Network (SCN) analysis
**UKB_SCN_Analysis_R1.R**

## Structural covariance network construction
This section includes:
1. Residualisation of regional grey matter volumes for predefined covariates.
2. Construction of subgroup-specific SCN adjacency matrices.
3. Calculation of between-group differences in structural covariance coefficients (Δr).
4. Visualisation of subgroup-specific adjacency matrices and between-group difference matrices.

## Global structural covariance network comparisons
The analytical workflow includes:
1. Application of a series of correlation thresholds to each SCN.
2. Calculation of the proportion of retained network connections at each threshold.
3. Construction of edge-retention curves.
4. Calculation of the area under each edge-retention curve.
5. Estimation of between-group differences in AUC (ΔAUC).
6. Participant-level permutation testing to evaluate statistical evidence for between-group differences in global SCN connectivity.

## Identification of regional backbone network alterations
The analytical workflow includes:
1. Calculation of between-group differences in Pearson correlation coefficients.
2. Separate ranking of positive and negative Δr edges according to their absolute magnitude.
3. Identification of the top 10% of edges within each direction as candidate backbone edges.
4. Edge-specific, two-sided permutation testing of candidate edges.
5. Benjamini–Hochberg false discovery rate (BH-FDR) correction for multiple comparisons.
6. Construction of binary and weighted adjacency matrices representing statistically significant backbone edges.

## (Future works) - Representing network connectivity differences using hazard ratios.
We explored the feasibility of using hazard ratios (HRs) to quantify between-group differences in global structural covariance network (SCN) connectivity. However, a methodological concern emerged regarding the potential violation of the independence assumption, as edge-retention events within an SCN are not necessarily independent. However, we feel HR maybe useful in some other network constructions where events of individual edge disconnections maybe more independent on each other when compare to SCN. The experimental scripts, together with an SCN simulator, are available in the 01_structural_covariance_analysis/Experimental-Represent-Network-Use-HR directory to facilitate future methodological investigations and developments in biostatistics and network science.

# Project 2: Longitudinal bivariate latent change score analysis
**UKB_BLCS_Analysis_R1.R**

This module applies bivariate latent change score (BLCS) models to investigate longitudinal associations between WMH accumulation and regional grey matter volume changes. The BLCS framework simultaneously estimates bidirectional longitudinal associations between two imaging measurements acquired at two time points.
The model evaluates:
1. WMH-to-grey matter coupling: Whether baseline WMH burden is associated with subsequent regional grey matter volume change.
2. Grey matter-to-WMH coupling: Whether baseline regional grey matter volume is associated with subsequent WMH volume change.
3. Self-feedback associations: Whether baseline WMH or regional grey matter volume is associated with its own subsequent change.
4. Baseline covariance: Covariance between baseline WMH and regional grey matter volumes after covariate adjustment.
5. Change-score residual covariance: Covariance between latent WMH and regional grey matter volume changes after accounting for the modelled predictors.
6. The models account for baseline age, sex and eTIV, with additional adjustment for the inter-scan interval in the latent change-score regressions.

BLCS models are implemented using the lavaan package in R, with robust maximum likelihood estimation.

# Dependency requirements:
The scripts were built based on R (Version 4.5.0). Required R code libraries were summarized within each R script.
