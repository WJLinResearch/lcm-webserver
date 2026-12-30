# LCM 1.1.9

LCM (Lipid Connectivity Map) retrieves experimentally observed lipidomic perturbation signatures from 480 Atlas profiles and 112 source families using 58 measurement-compatible fingerprints.

Website software: **1.1.9**. Python distribution and R client: **1.1.3**, unchanged. Scientific engine: **1.1.1+sourcefix1**. Website interface: **2026.12.30.9**. Canonical anonymous service: https://lcm-analysis-219891166919.asia-east1.run.app/ . Source release: https://github.com/WJLinResearch/lcm-webserver/releases/tag/v1.1.9 . The release manifest records exact package and archive hashes.

Scientific data **1.1.2+ins1efix1** corrects the organism of only `islet2023|INS1E` from mouse (10090) to rat (10116), based on the original study (PMID36543979; DOI10.1038/s41556-022-01027-2), source workbook and Cellosaurus CVCL_0351. The same study's mouse-islet profiles remain mouse. Organism-specific target keys, compatibility, saved results and display/export metadata are synchronized. All numerical lipid measurements,58fingerprint effects,QC values and computational source code remain unchanged. Benchmark cohort IDs,methods,thresholds and weights are retained; metadata-dependent results are corrected rather than forced to preserve old values. Species Amount remains the default.

![LCM workflow schematic](software/web/assets/LCM_workflow.svg)

This schematic describes the analysis workflow. Similarity supports hypotheses for testing and does not establish causality. The final vector figure was assembled programmatically, with ChatGPT-assisted conceptual sketches and palette suggestions.

Permanent software archive: https://doi.org/10.5281/zenodo.25794522 . Prior versions remain available.

## Installation and use

Install `lcm_research-1.1.3-py3-none-any.whl` with pip. Install the R source package `LCMresearch_1.1.3.tar.gz` and point `LCM_PYTHON` to the installed Python engine. Local user-owned input preparation, fingerprints and pair comparisons work without the Atlas. Remote Atlas retrieval uses the same protected service as the website. See packages/python/README_SUMMARIES.md and the website Tutorial/API guide.

Species Amount Standard/Strict/Exploratory contain 206/180/354 profiles; membership varies by fingerprint. Atlas inclusion does not imply gene-reference eligibility or QC pass. Global QC remains unknown for 15 Shared-panel Percentage configurations. The current catalog SHA256 is `f34200cc343f4a750091172c531134b8f33278b77906eee0db901d8410309ed8`.

## Availability and scope

Author-owned software is MIT licensed. Original source measurements retain their own terms and are obtained from cited repositories and publications. The public software includes definitions and versioned QC/reference metadata, but excludes the full operational numerical Atlas, original measurement arrays, detailed benchmark outcomes, private reviewer archives, user uploads, jobs and credentials. Confidential reviewer access and source reconstruction instructions are supplied separately in the submission materials. This software archive alone does not claim full data-inclusive offline reproduction.

The illustrative website examples support trying the input/output workflow; they do not constitute independent validation. Research use only. Similarity is not causality or a calibrated target probability. OpenAI ChatGPT and Codex assisted with coding, testing and drafting; Wen-Jen Lin reviewed the work and retains responsibility.

Website1.1.9 additionally corrects the two exact MTBLS81 fed/fasted profile display labels to source-verified mouse hepatocyte lipid droplets; raw context and numerical/scientific results are unchanged.
