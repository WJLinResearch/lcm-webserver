# Browser upload comparison

Upload queries are calculated in the browser against all **216 experimental reference profiles** (205 genetic and 11 compound profiles). A profile receives a finite score only when the selected fingerprint's reference eligibility, feature support and numerical requirements are met. Uploads have no declared atlas identity, so self-exclusion is limited to Explore database, where the selected profile ID is known.

The browser library indexes **existing published LCM derived outputs**: log-response coordinates, geometric group means, mean per-sample percentages, full-panel response summaries and exact shared-panel summaries. Original source workbooks, sample-level matrices and sample identities are not distributed. Library identity is tied to the frozen atlas SHA-256. Files and checksums are listed in `upload-reference/manifest.json`.

Species and molecular-species abundance scores use their signed cosine definitions and 15-feature minimum. Chain composition retains the existing five-coordinate joint and three-coordinate scalar grouping thresholds, plus equal class weighting for Compare by class. Class pooling retains the existing fingerprint definition. The historical scientific benchmarks are unchanged.

Full-panel Percentage uses each profile's original supported pool. Shared-panel Percentage and class pooling require an exact available reference-panel summary. If an uploaded query creates a new panel without the required exact summary, that comparison is **Unscored** (`shared_panel_statistics_unavailable` or `reference_panel_statistics_unavailable`). Reference support is limited to coordinates present in the existing published derived outputs. No sample matrices are reconstructed from means, no approximate subset denominator is substituted, and no best-of-fingerprints selection is performed.

Query quantities are pooled per sample before response or percentage calculation. Fold-change-only queries can support species/molecular-species response matching, but cannot supply class/acyl pooling or composition denominators. Unsupported annotations and overlapping sum/molecular rows are reported. Library files are loaded on demand with bounded parallel requests; uploads are not sent to a remote analysis server.

Amount display retains the same four Query/Reference Ctrl/Exp bars in Raw and Log₁₀. Log bars start at their labelled positive lower bound, not zero; each profile keeps its own axis. Log axes retain original-unit labels and accept any positive value, including amounts below one. Zero/nonpositive values and NA are explicitly distinguished. Plot scale changes do not change a score.

## Verification scope

Four source-specific Species fixtures reproduced every previously finite comparison with maximum score discrepancy below 1e-15. Three molecular-species fixtures did likewise. A raw-sample pooling fixture was checked for pooled/class joint composition and pooled Double Bond Number, across abundance, full-panel and shared-panel modes, with maximum difference below 1e-6 relative to the previously published eight-significant-digit chain display summaries. Class abundance reproduced its cached finite scores. These are numerical implementation checks, not new biological validation.
