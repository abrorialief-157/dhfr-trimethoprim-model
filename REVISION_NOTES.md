# Revision notes

## Scientific corrections made
1. Corrected the P21L normalization. The previous package divided the Cammarata P21L `Ki` (5.14 nM) by the WT `Ki` from another paper (4.59 nM), which mixed experimental sources. The revised data use Cammarata's matched WT `Ki` (0.165 nM), giving a within-study P21L fold-change of 31.15.
2. Restricted the primary docking-versus-literature validation to five variants (L28R, W30R, A26T, D27E, F153S) whose kinetic values share the Tamer et al. dataset reproduced in Cetin et al. (2025). P21L is presented separately and is not pooled into the primary correlation.
3. Clarified that Cetin et al. (2025) reuses previously reported biochemical data; it is not a new experimental kinetic dataset. Tamer et al. (2019) is cited as the underlying source for the values in that table.
4. Recomputed the validation statistics: Spearman rho = 1.00, n = 5, exact two-sided permutation p = 0.0167; RMSE = 1.384 in log2 fold-change; geometric-mean underestimation = 2.45-fold.
5. Added the kinetic input table and the source-matched WT Ki reference column.
6. Corrected the enzyme-baseline description: Km and Ki are literature-derived, while Vmax, F, kx and ky are assumed or calibrated.
7. Removed claims that the population model is clinically calibrated. The variable u is described as a model drug-supply rate, not a clinical dosing recommendation.
8. Rewrote the inoculum-effect discussion so that evidence from other antibiotic systems is not presented as TMP-specific validation.
9. Added a related-work section and expanded the bibliography to 32 references. Seventeen of the 32 references are from 2022–2026 (53.1%).
10. Added explicit limits for absent MIC data and incomplete docking protocol metadata.

## Current numerical highlights
- WT transcritical threshold: 0.0420448 µg/mL/h.
- WT saddle-node threshold: 0.4402384 µg/mL/h.
- P21L matched-study Ki fold-change: 31.1515; corresponding Ki-proxy thresholds: 1.30976 and 13.7141 µg/mL/h. Cammarata et al. also report a direct IC50 fold-change of 10.784, giving alternative thresholds 0.45342 and 4.74767 µg/mL/h.
- Primary five-variant docking validation: rho = 1.00; exact p = 0.0167; RMSE(log2) = 1.38446.
- Enzyme-level baseline maximum real eigenvalue over the tested scan: -0.05 min^-1; the equilibrium is stable throughout the tested range.

## Still needed before external journal submission
- Recover and include the full docking protocol: receptor and ligand preparation, protonation/tautomer states, grid/search-box center and dimensions, exhaustiveness, random seed, and redocking details. The uploaded archive only states Vina 1.2.7 and PDB 6XG5.
- Confirm the project docking table values and the reported 0.33–0.34 Å redocking RMSD against the original docking report.
- Add the author's preferred institutional email if the target journal requires it.
- Deposit the exact code/data archive to a public repository and replace the availability statement with the DOI/URL once it exists.
- Add funding/acknowledgment information based on the actual project circumstances.
- Add MIC or TMP-specific inoculum-series data if the paper is to make experimentally validated claims about TMP population-level inoculum effects.
- Confirm the target journal's scope, formatting, reference-count policy, and any specific Q1–Q10 assessment rubric. That rubric was not included in the uploaded files, so no Q1–Q10 score has been invented.
