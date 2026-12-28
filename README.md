# LCM release candidate 1.1.0-rc1

LCM (Lipid Connectivity Map) matches lipidomic perturbation signatures with 480 Atlas profiles from 112 source families using 58 fingerprints. The 108 displayed Lipid classes include classes, subclasses and composition-defined headgroups.

Scientific engine: `1.1.0.dev1+response1`. Website: `2026.12.27.49`. Python distribution: `1.1.0rc1`. R source package: `1.1.0` (Config/LCM/Release `1.1.0-rc1`). The R interface baseline is UI48 and is compatible with UI49; UI49 aligns downloads and release documentation without a scientific change.

Review: https://response1-review---lcm-analysis-5dgwzvrywq-de.a.run.app/?ui=20261227.49#home
Canonical: https://lcm-analysis-219891166919.asia-east1.run.app/
UI49 is deployed at the canonical service after author approval. This source release accompanies the frozen current study; research-input archival deposition and confidential reviewer access remain in preparation. No current-study archival DOI is claimed.

## Reference sets and results

For Species Amount, Standard206 =180 QC-passed+26 eligible QC-unknown; Strict180; Exploratory353. Atlas480 is broader than gene references. Technical eligibility is433; biological QC is218 passed/179 not met/83 unknown. Reference membership overlaps and varies by fingerprint. The immutable manifest key `technical_S1=353` is a legacy alias for Exploratory gene eligibility, not the technical total433.

Frozen target Top-10 recovery is51/98 development and19/39 retrospective external for Species Amount; Integrated is43/98 and17/39. External MRR is0.213835 and0.306362 respectively. Integration is complementary, not uniformly superior. Examples are illustrative, not independent validation.

## Install and run

Install the Python wheel or `python -m pip install ./packages/python`; use `from lcm_v1 import prepare_input, LCMClient`. Install R dependencies jsonlite/curl, then `R CMD INSTALL packages/R/LCMresearch`. Set `LCM_PYTHON` to the installed engine interpreter for local R calls. Local fingerprints, own-reference pairs, input mapping and saved-result summaries need no Atlas or API. Atlas matching uses the protected HTTPS API and shared service limits. See the accompanying tutorial and function documentation.

Local Atlas retrieval requires the independently authorized exact catalog SHA256 `9f521df162f12f78ebc96f37fb46f58ede3422a5e80db18389dbc073f8024242`. No arbitrary replacement database, arbitrary QC/overlap thresholds or new prediction model is offered. Declared input design, organism, direction, reference tier, configurations, study exclusion, replay seed and existing integration controls remain supported.

## Reproducibility and publication gate

This source candidate contains no private catalog, original measurements, tutorial numeric payloads, jobs, credentials or Git history. It is not a complete data-inclusive reconstruction archive. Frozen definitions, provenance, QC, membership, cohorts and complete saved benchmarks accompany the submission package. The historical DOI10.5281/zenodo.25571744 archives an earlier web2 snapshot, not this study. The current release requires approved archival deposition and confidential reviewer data access before submission.

MIT applies to author-owned software; source datasets retain their terms. AI-assisted software/document work is disclosed; the human author retains responsibility. Wen-Jen Lin, n173072@mail.hosp.ncku.edu.tw.
