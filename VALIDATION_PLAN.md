# Validation plan

The goal is to test whether each QC signal predicts success for a specific downstream analysis. A single generic quality label is not enough.

## Study design

1. Choose one primary endpoint for each assay before fitting a model.
2. Build a matched FFPE and fresh-frozen cohort that covers several tissues, fixation conditions, block ages, sites, extraction kits, and library or search protocols.
3. Split data by site or batch rather than by file. Keep one external cohort untouched until the analysis plan is locked.
4. Compare each proposed score with established upstream QC measures and simple baseline models.
5. Report confidence intervals, calibration, discrimination, missing-data rates, subgroup results, and the practical cost of false passes and false failures.
6. Lock preprocessing, thresholds, and modality weights before running the external holdout.
7. Publish the sample manifest, software environment, analysis code, and de-identified derived benchmark data when permitted.

Clinical utility would need a separate prospective study and the relevant governance. This validation plan is for research use.
