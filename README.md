# Vistula River turbidity from Sentinel-2 (MSc thesis showcase)

Code showcase from my MSc thesis at the University of Milan:
*"Spatiotemporal Assessment of Water Quality and Environmental Threats in the Vistula River (Warsaw) Using Remote Sensing Techniques"* (supervisor: Prof. Antonella Senese; research stay at SGGW Warsaw, 2026).

## What the project does
- Builds match-ups between in-situ water-quality samples (turbidity, TSS) and Sentinel-2 L2A pixels in Google Earth Engine.
- Trains Random Forest models in R with band and index predictors.
- Validates the models with **buffered leave-one-station-out (LOSO) cross-validation**, so that the reported accuracy reflects new locations and not spatial leakage.
- Maps turbidity along the river for many acquisition dates and summarises seasonal and longitudinal patterns.

## Workflow
1. `gee/` — Google Earth Engine (JavaScript): cloud and water masking, pixel extraction at sampling stations, match-up time window.
2. `R/` — data cleaning, Random Forest training (`ranger`), buffered LOSO validation, permutation importance, figures.
3. `figures/` — example outputs.

## Tools
Google Earth Engine (JavaScript) · R (`ranger`, `terra`, `dplyr`, `ggplot2`) · QGIS

## Data
The in-situ monitoring data belong to the data provider and are **not included**. Scripts run on a data table with the same column structure.

## Status
Thesis in progress (defence planned for February 2027). A journal manuscript is in preparation; full results will be shared after publication.

## Author
Abbas Anali — MSc candidate, University of Milan
ORCID: 0009-0000-3184-5872 · LinkedIn: linkedin.com/in/abbas-anali
