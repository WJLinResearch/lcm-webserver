# LCM 1.1.5

LCM (Lipid Connectivity Map) retrieves experimentally observed lipidomic perturbation signatures from 480 Atlas profiles and 112 source families using 58 measurement-compatible fingerprints.

Website software: **1.1.5**. Python distribution and R client: **1.1.3**, unchanged. Scientific engine: **1.1.1+sourcefix1**. Website interface: **2026.12.30.5**. Canonical anonymous service: https://lcm-analysis-219891166919.asia-east1.run.app/ . Source release: https://github.com/WJLinResearch/lcm-webserver/releases/tag/v1.1.5 . The release manifest records exact package and archive hashes.

This website-only patch corrects the Citation DOI/version mapping and adds bounded JSON requests plus explicit initial-load retry guidance. It retains the previous website input/state handling, JSON display serialization, export provenance, route-to-profile synchronization and query-selector consistency. Executed result headers retain the selected fingerprint list. Scientific formulas, input preparation, QC thresholds, reference membership, cohorts, weights and scientific conclusions are unchanged. Species Amount remains primary; All eligible fingerprints and Integrated provide complementary views.

![LCM workflow schematic](software/web/assets/LCM_workflow.svg)

This schematic describes the analysis workflow. Similarity supports hypotheses for testing and does not establish causality. The final vector figure was assembled programmatically, with ChatGPT-assisted conceptual sketches and palette suggestions.

Permanent software archive: https://doi.org/10.5281/zenodo.25769883 . Prior versions remain available.

## Installation and use

Install `lcm_research-1.1.3-py3-none-any.whl` with pip. Install the R source package `LCMresearch_1.1.3.tar.gz` and point `LCM_PYTHON` to the installed Python engine. Local user-owned input preparation, fingerprints and pair comparisons work without the Atlas. Remote Atlas retrieval uses the same protected service as the website. See packages/python/README_SUMMARIES.md and the website Tutorial/API guide.

Species Amount Standard/Strict/Exploratory contain 206/180/354 profiles; membership varies by fingerprint. Atlas inclusion does not imply gene-reference eligibility or QC pass. Global QC remains unknown for 15 Shared-panel Percentage configurations. The current catalog SHA256 is `154bdc27f1c61d8cd09eea54783c7554a26135225bd6aa8d84fb4c6601f1c568`.

## Availability and scope

Author-owned software is MIT licensed. Original source measurements retain their own terms and are obtained from cited repositories and publications. The public software includes definitions and versioned QC/reference metadata, but excludes the full operational numerical Atlas, original measurement arrays, detailed benchmark outcomes, private reviewer archives, user uploads, jobs and credentials. Confidential reviewer access and source reconstruction instructions are supplied separately in the submission materials. This software archive alone does not claim full data-inclusive offline reproduction.

The illustrative website examples support trying the input/output workflow; they do not constitute independent validation. Research use only. Similarity is not causality or a calibrated target probability. OpenAI ChatGPT and Codex assisted with coding, testing and drafting; Wen-Jen Lin reviewed the work and retains responsibility.
