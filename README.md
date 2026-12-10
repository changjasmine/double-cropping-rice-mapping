# Double-Cropping Rice Mapping with MODIS Time Series

Google Earth Engine (GEE) JavaScript scripts for mapping potential double-cropping rice areas using MODIS vegetation and water indices, cropping intensity, dynamic time warping (DTW), and supervised classification.

The workflow accompanies the study *Mapping double-cropping rice extent on the Indo-China Peninsula using dynamic time warping and density-based clustering*.

## Workflow and files

Each script contains its own helper functions and can be pasted into the GEE Code Editor. The files are independent source files, but their data dependencies must be prepared separately.

| File | Purpose | Main output |
| --- | --- | --- |
| `step0_cropping_intensity.js` | Detect peaks and valleys over three calendar years and calculate MIDR3 | Cropping counts, potential-area mask, and sampled points |
| `step1_sample_time_series.js` | Extract smoothed annual time series for five indices | Sample tables with 23 temporal values per index |
| `step2_exclusion_mask.js` | Combine land-cover, water, vegetation, built-up, terrain, and snow exclusions | Annual exclusion masks |
| `step2_1_clean_samples.js` | Remove sample points in excluded areas | Cleaned sample table |
| `step3_dtw_mapping.js` | Calculate minimum DTW distance to supplied reference curves | Four index-specific DTW distance rasters |
| `step4_expand_split_samples.js` | Transfer labels between years with similar time series and split samples | Expanded samples, training set, and validation set |
| `step5_classification.js` | Train CART and random forest classifiers using DTW or EVI features plus terrain | Classified maps |
| `step6_accuracy.js` | Compare predictions against validation labels | Confusion matrix, overall accuracy, producer's accuracy, user's accuracy, and kappa |


Reference-curve clustering and external binary rice-map validation are **not included**. Step 3 requires reference curves prepared outside this repository. It computes a minimum across each supplied curve table; it does not independently derive reference curves for all 16 classes.

## Requirements

- Access to the [Google Earth Engine Code Editor](https://code.earthengine.google.com/) through an enabled project.
- Read access to the required input assets and permission to create output assets or Drive exports.
- Point samples, reference-curve tables, and a study-area boundary.

No local JavaScript package installation is required for Code Editor execution. These files use GEE globals such as `ee`, `Map`, `Export`, and `print`; they are not standalone Node.js programs.

## Input data

Public datasets used by the workflow include MODIS MOD09A1 Collection 6.1 surface reflectance, MODIS MCD12Q1 land cover, JRC surface-water history, JAXA elevation and forest products, and GHSL built-up surface data.

The scripts also contain original private asset identifiers. Those identifiers do not grant access, and the corresponding data are not bundled with this release.

| Input | Requirements |
| --- | --- |
| Study area | An accessible GEE FeatureCollection |
| Sample points | Point geometries with numeric `year` and `type`; scripts also select metadata such as `count`, `lat`, `lon`, `id`, `month`, and `water` |
| Reference curves | Non-null numeric properties `EVI1`–`EVI23`, `LWSI1`–`LWSI23`, `NDWI1`–`NDWI23`, or `CIWI1`–`CIWI23`, matching the table's index |
| Intermediate rasters | Masks, MIDR3 counts, DTW distances, and classification images for matching years and study areas |
| Training and validation tables | Separate outputs from the sample-splitting step |

`LWSI` is retained as the legacy code/property spelling of LSWI. An exclusion-mask value of 1 means excluded; 0 means retained.

## Running the workflow

1. Copy a script into the Code Editor.
2. Replace its private input asset paths with accessible equivalents. Replace output paths containing `YOUR_PROJECT` with a writable project asset path.
3. Set the study year, year lists, study-area boundary, and related input paths consistently. The example defaults differ between scripts and must not be treated as a connected configuration.
4. Start with a small study area and one target year. For MIDR3, ensure imagery is available for the preceding and following years as well.
5. Run the relevant preprocessing scripts and start the generated exports manually from the **Tasks** panel.
6. Register exported outputs as accessible GEE assets and update downstream paths. A Drive export does not automatically become an Earth Engine asset. Specify destinations for asset exports before submitting tasks.
7. Prepare reference curves from the extracted time series using the external clustering procedure, then run DTW mapping.
8. Expand and split the samples, train classifiers using the training-only table, and evaluate with the held-out validation table.

Step 5 creates classification exports for two feature sets: four DTW distances plus terrain, or selected annual EVI nodes plus terrain. It evaluates CART and random forests with several tree counts.

## Parameters and implementation choices

| Setting | Current implementation |
| --- | --- |
| Reflectance scaling | MOD09A1 values multiplied by 0.0001 in index expressions |
| EVI2 | Includes the factor 2.5 |
| Annual time series | 23 observations selected at approximately 16-day intervals |
| Whittaker smoothing | Lambda 0.1; difference order 10 |
| Potential double-cropping range | MIDR3 from 4 to 8, inclusive |
| Stable-year threshold | EVI DTW distance below 1 |
| Training / validation split | Approximately 70% / 30%, with seed 42 and coordinate-based site keys |
| Sampling scale | 500 m |

The Myanmar-specific valley parameter requires configuring `MM_REGION`; otherwise the default value is used throughout the study area.

This revision corrects array handling in smoothing, DTW initialization, reflectance scaling, index/band inconsistencies, and the training-table reference. It also standardizes steps 1, 3, and 4 to calendar-year series and substitutes GHSL P2023A built-up surface at epoch 2000 for the legacy GHSL input. These changes can affect results. Regenerate reference curves and intermediate assets rather than combining corrected calculations with historical outputs.

The source Markdown and scripts differed in several scientific settings. Current settings follow the revised scripts and have not been independently checked against every detail of the full manuscript.

## Class labels and accuracy assessment

| Code | Class | Code | Class |
| --- | --- | --- | --- |
| 1 | Barley | 9 | Potato |
| 2 | Barren land | 10 | Rice, including single-cropping rice |
| 3 | Built-up land | 11 | Shrubland |
| 4 | Cassava | 12 | Sugarcane |
| 5 | Cotton | 13 | Water |
| 6 | Forest | 14 | Wheat |
| 7 | Grassland | 15 | Double-cropping rice |
| 8 | Maize | 16 | Triple-cropping rice |

Code 0 represents exclusions applied during post-processing. The accuracy script includes codes 0–16 in a 17 × 17 matrix, with reference labels in rows and predictions in columns, so predictions excluded as 0 are counted. Samples without a prediction are reported separately and do not contribute to the matrix.

## Validation and limitations

- All eight scripts passed `node --check` during preparation. This verifies syntax only, not Earth Engine API behavior, asset availability, or computed results.
- Cloud execution, export completion, asset schemas, and processing quotas remain unverified.
- Exact repeated locations share a split key. Nearby locations within the same MODIS pixel may still cause spatial dependence; conflicting labels and spatial blocking require additional review.
- Missing observations are filled with temporal means for smoothing; fully missing pixels remain masked. No additional MODIS cloud-quality screening was introduced in this revision.
- The forest mask retains a multi-year aggregation and is not a year-specific dense-forest assessment.
- The final mapping step uses supervised classification. It is not a direct nearest-DTW-class assignment.

Before a validated release, complete a small-area run through all stages, inspect non-null sample counts and intermediate rasters, verify separation of training and validation data, and complete the export tasks. Then evaluate the full study area and years.

## Citation and licensing

When using this workflow, cite the associated study and the underlying datasets. Final author details, publication metadata, and any archival DOI should be added by the repository authors when available.

No software license is specified in this folder. Public availability alone does not grant unrestricted reuse rights. The authors should add an appropriate `LICENSE` before a formal release. Input datasets retain their respective terms of use.

## References

- [MOD09A1 Collection 6.1 data catalog](https://developers.google.com/earth-engine/datasets/catalog/MODIS_061_MOD09A1)
- [Earth Engine array projection](https://developers.google.com/earth-engine/apidocs/ee-image-arrayProject)
- [GHSL P2023A built-up surface](https://developers.google.com/earth-engine/datasets/catalog/JRC_GHSL_P2023A_GHS_BUILT_S)
