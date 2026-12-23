# Chain composition calculation update — 2026-12-09

Sum-composition Chain length and Double Bond Number now pool by the selected numeric value, without splitting by chain count, sphingolipid backbone, linkage or oxygen annotation. Compare by class additionally retains lipid class. The four affected configurations have been recalculated for all 216 query profiles against the other 215 profiles in all three response modes. Joint Chain composition and Individual acyl-chain atlas comparisons retain their previous values.

Sphingolipid sum composition **includes** the sphingoid base. Individual acyl chains **excludes** the base, retaining only explicitly assigned fatty-acyl chains. Cer 18:1;O2/16:0 therefore contributes 34:1 in Sum composition and 16:0 in Individual acyl chains. Cer 34:1;O2 alone cannot supply an individual chain assignment.

Quantities are added within each sample before calculating percentages, experimental-versus-control responses or cosine similarities. Support thresholds are unchanged. These optional views remain exploratory; the manuscript benchmark is unchanged.

Browser upload chain eligibility has also been aligned with the native Atlas adapter for single-chain lysolipids, CE, free FA and ether partial-chain assignments. See [calculation details](CHAIN_COMPOSITION.md).
