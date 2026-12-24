# LCM

LCM: a web server for lipidomic perturbation signature matching and reference atlas exploration.

**Public web service:** https://lcm-analysis-219891166919.asia-east1.run.app

LCM is a quality-aware perturbation reference atlas and interactive cross-study signature retrieval platform for biological hypothesis generation. The frozen scientific version is **1.0.0rc3**: Atlas480, Standard204, Strict179 and Exploratory353 for species-abundance matching. Counts vary by configuration. Similarity is not a probability or a clinical diagnosis.

Operational UI release: `v1.0.0rc3-web4`; the scientific version remains `1.0.0rc3`. Earlier snapshots are described below.

## Scope of this source release

This independent repository contains author-owned source code for the Python engine, R/API clients, website, local/GCS durable jobs, Docker configuration and pinned dependencies. It contains no private Git history, credentials, user uploads, original sample matrices, controlled numeric catalog, or numerical tutorial payloads. QC, membership and frozen summary ledgers are author-generated outputs. Their source identifiers preserve provenance; they do not relicense source datasets.

The frozen numeric catalog and necessary validation inputs are **not** included. Full offline matching and website demonstrations require those authorized assets; this source release alone is not a complete data-inclusive reproduction package. Use the public website/API for currently available interactive examples. Reviewer numeric access and a permanent archive DOI are being prepared separately; no DOI or confidential access link is claimed here.

## Installation and public API

Python 3.13 matches the accepted container. Install the client/engine with `python -m pip install ./packages/python`. API examples: `software/web/nar_docs/python_example.py` and `software/web/nar_docs/R_example.R`. For the R package, install `jsonlite` and `curl`, then run `R CMD INSTALL packages/R/LCMresearch`. Complete API documentation: https://lcm-analysis-219891166919.asia-east1.run.app/api-doc . Examples call the shared public analysis engine without downloading the catalog. The R author roles are package metadata; no manuscript CRediT assignment is implied.

## Local website with an authorized catalog

Set `LCM_ATLAS` to an authorized copy with SHA-256 `1d9cb67c9b217209e6c793a7ce0bcc955730ad1ba5f31cff1e27f97346f182a3`, set `PYTHONPATH=packages/python`, `LCM_JOB_BACKEND=local`, and a private `LCM_JOB_DIR`. Run `python software/api.py`. Missing or mismatched catalog data fail closed. Do not substitute fabricated or older data. Numerical tutorial assets are required separately for tutorial endpoints. Local runtime dependencies are in `software/requirements-observed.txt`; the pinned AMD64 production lock is `deployment/requirements-amd64-hashed.lock`.

For the production Docker build, obtain the hash-locked wheels into `deployment/wheelhouse` using the lock, e.g. `python -m pip download --require-hashes --only-binary=:all: --platform manylinux2014_x86_64 --python-version 313 --implementation cp --abi cp313 -r deployment/requirements-amd64-hashed.lock -d deployment/wheelhouse`. Some locked wheel tags can require a matching newer manylinux platform; verify each hash and use an AMD64 Python 3.13 builder when resolving tags. Then `docker build --platform linux/amd64 -f deployment/Dockerfile .`. Wheel binaries and the catalog are excluded from this repository. The base-image digest and all dependency hashes remain pinned.

## Version and validation limits

`packages/python/lcm_v1/version_manifest.json` is the immutable scientific manifest; its historical `production_deployed: false` field describes its original freeze, not current operational availability. `DEPLOYED_VERSION.json` records the current deployment separately. No scientific thresholds, memberships, frozen205 baseline or accuracy benchmarks were changed for this release. External39 is retrospective and outcome-exposed: Top-10 18/39, enrichment 1.5955, source-clustered 95% CI 0.9097–2.2119. The interval includes one. Website examples are exposed demonstrations, not independent validation.

## License and citation

Copyright (c) 2026 Wen-Jen Lin. Author-owned software is licensed under MIT; read `LICENSE` and `LICENSE_SCOPE.md`. Third-party dependencies and source datasets retain their own licences and attribution. The directory named `vendor` holds bundled frozen LCM workflow modules, not a claim that external libraries or source datasets are MIT. Standard external libraries are dependencies and are not bundled here. AI-assisted software and documentation were prepared with ChatGPT/Codex; scientific responsibility rests with the human author.

Wen-Jen Lin, Education Center, National Cheng Kung University Hospital, College of Medicine, National Cheng Kung University, Tainan, Taiwan. Contact: n173072@mail.hosp.ncku.edu.tw. Manuscript in preparation; no DOI is assigned. Do not infer institutional endorsement or an independently validated predictor.

## Web refinement 2

This source snapshot accompanies production revision lcm-analysis-00011-pr7. Human-facing QC labels use “QC not met”; immutable API/status enums retain `failed`. Scientific version 1.0.0rc3, cohorts and numerical engine are unchanged. The source-only archive is published at https://doi.org/10.5281/zenodo.25571744; its anonymous download was verified against SHA-256 `15d31609f7e58c7073b8e27118f26472a95d457d1de034ea89363dd03b5ffd0f`. The immutable archived source snapshot is Git tag `v1.0.0rc3-web2`. This software DOI does not provide or license the excluded numerical catalog.

## Web refinement 3

Production revision `lcm-analysis-00014-stc` uses a shared results interface for stored atlas profile comparisons and uploaded-signature matching. Ranking, response scatter/heatmap, signed lipid contributions and CSV/SVG/PNG exports share the same presentation; their original scoring units remain distinct. The homepage adds metadata-driven species donuts, perturbation bands and context tiles alongside overlapping lipid-class coverage bars. Scientific engine, membership, QC, cohorts and statistical results remain 1.0.0rc3. The previous Zenodo web2 source DOI remains an immutable prior snapshot; this web3 version is available from the matching GitHub tag. Numerical catalogs and tutorial inputs are excluded from this software release.


## Web refinement 4

Production revision `lcm-analysis-00021-tvf` nests Profile comparison and Similarity ranking under Browse profiles. Checkbox comparisons and heatmaps stay below the browse table; profile clicks open the ranking sub-tab. Ranking, Lipid values, and Names & sources are horizontal result tabs, with compact plots and complete CSV exports.

Uploads accept CSV/TSV and an explicitly selected lipid column, with sample-group files and unambiguous query/reference selection. `/api/input-preflight` distinguishes accepted spellings, deterministic Goslin 2.2.5 equivalent-name conversions, valid but unsupported structures, missing quantities, and conflicting measurement pools. Analyze applies safe spelling conversions by default; users can download the original-name mapping. No AI or external naming service is used. No quantities are changed, missing values imputed, or conflicting pools silently summed. Optional pool exclusion requires explicit user action. The browser holds the pre-conversion mapping; download it and the prepared input to preserve provenance, because a reopened server job stores the submitted prepared input rather than this original-name map.

This is an input/presentation update, not a change to the frozen retrieval engine or validation results. Standardization cannot add unsupported lipid classes or infer absent chemical structure. A source-only release is not the excluded numerical data archive. The existing Zenodo DOI remains the immutable web2 snapshot; web4 is identified by this GitHub tag and SHA-256 manifest.
