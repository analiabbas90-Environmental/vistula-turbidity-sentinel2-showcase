# Vistula River turbidity from Sentinel-2 (MSc thesis showcase)

Code showcase from my MSc thesis at the University of Milan:
*"Spatiotemporal Assessment of Water Quality and Environmental Threats in the Vistula River (Warsaw) Using Remote Sensing Techniques"* (supervisor: Prof. Antonella Senese; research stay at SGGW Warsaw, 2026).

![Turbidity map of the Vistula River, low-flow date](figures/turbidity_map_low_flow.png)
*Example output: Sentinel-2 turbidity map of the Vistula between Warsaw and Płock on a low-flow date (2020-04-12), with close-ups of the Warsaw outfalls and the Narew confluence.*

## What the project does
- Matches in-situ turbidity samples with Sentinel-2 L2A pixels (Google Earth Engine; water pixels within 30 m, time window of 5 days or less).
- Trains Random Forest models in R on 10 bands and 10 spectral indices.
- Validates the models with **buffered leave-one-station-out (LOSO) cross-validation**, so the reported accuracy reflects new locations and is not inflated by spatial leakage. Image-grouped and temporal hold-out designs are also included.
- Applies the model to many Sentinel-2 dates and maps turbidity along about 120 km of the river.

## Repository content
| Path | What it does |
|---|---|
| `R/train_validate_rf_buffered_loso.R` | RF training (raw and log with Duan smearing); image-grouped, LOSO, buffered LOSO and temporal validation; repeated splits; final model |
| `R/predict_turbidity_maps.R` | Window-wise map prediction for many dates: corridor mask, nodata handling, 3 x 3 smoothing, water mask, features, RF prediction, GeoTIFF output, longitudinal profiles |
| `figures/` | Study-area map and an example turbidity map |

## Study area
![Study area map](figures/study_area_map.png)
*Study reach of the Vistula River (Poland) with sampling stations, gauges, wastewater outfalls and tributary mouths.*

## Tools
Google Earth Engine · R (`randomForest`, `terra`, `dplyr`, `ggplot2`) · QGIS

## Data
The in-situ monitoring data belong to the data provider and are **not included**. The scripts run on a table with the column structure described in each script header.

## Status
Thesis in progress (defence planned for February 2027). A journal manuscript is in preparation; full results will be shared after publication.

## Author
Abbas Anali — MSc candidate, University of Milan
ORCID: 0009-0000-3184-5872 · LinkedIn: linkedin.com/in/abbas-anali
