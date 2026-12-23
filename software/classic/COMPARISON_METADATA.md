# Comparison names and study details

`comparison-metadata.json` is a display-only annotation layer tied to the frozen atlas SHA-256. It provides 216 unique readable comparison labels across 37 experimental source families; `datasets.json` retains all 38 source families including the disease-only catalogue record.

- Study labels use verified first-author/year information, or a repository identifier when article metadata has not been verified.
- Comparison labels state the perturbation, control, species/model and distinguishing conditions. Unconfirmed control genotypes are not labelled WT.
- Details distinguish source quantification from the measurements available in LCM. Recorded measurement counts are not automatically independent biological replicates.
- Original profile IDs, source family IDs and context annotations remain accessible and searchable. They continue to identify all numerical result assets.
- No response vectors, score eligibility or historical benchmarks were changed by this annotation update.

## Recorded species discrepancy

`islet2023|INS1E` has a frozen Mouse target label (`10090|CERS2`), but the [source article](https://doi.org/10.1038/s41556-022-01027-2) identifies INS-1E as a rat cell line. The display layer uses Rat for the sample model and flags the discrepancy prominently. Historical target labels and species-adjusted benchmark results have not been revised. Homepage counts explicitly refer to recorded atlas species.

## Upload scope

Explore database displays precomputed comparisons across the full experimental atlas. Public Upload now calculates against all 216 experimental profiles using the existing published derived response and group summaries indexed in `upload-reference/`. No original sample matrices or source workbooks are distributed. Shared-panel percentages and class pooling require an exact reference-panel summary; unsupported new panels remain unscored. Candidate quality and feature support still determine which profiles receive a score.

## Dataset entry availability

All 38 source records remain listed. Only the 33 sources with at least one finite comparison under a supported UI setting have an Explore study link. Four experimental sources have no scorable results in the current release; the disease-only source is outside the experimental atlas. Opening a supported study retains the current comparison mode when available, otherwise selects a supported mode in a fixed order. It does not select a mode by similarity score. The Cers6 kidney study opens Chain composition because its lipid-species comparisons are unscored.
