# Data provenance

`dhfr_kinetics.csv` stores Km (µM), Ki (nM), and the matched WT Ki reference (nM) used to compute each variant's fold-change.

- WT, L28R, W30R, A26T, D27E, and F153S: biochemical values reproduced in Table 2 of Cetin et al. (2025), whose table footnote attributes the measurements to Tamer et al. (2019).
- P21L: Km and Ki from Cammarata et al. (2017); the matched WT Ki reference is 0.165 nM from the same study.
- Do not calculate P21L's fold-change using the 4.59 nM WT value from Tamer et al.; that was the cross-study normalization error corrected in this revision.

`docking_deltaS.csv` contains the six variant score differences relative to WT from the author's project docking results. These are not experimental binding free energies.

`p21l_ic50_sensitivity.csv` records the directly measured Cammarata et al. (2017) TMP IC50 values for WT (20.4 nM) and P21L (220 nM). Their fold-change is 10.78, distinct from the within-study Ki fold-change of 31.15; the paper reports both model scenarios to expose this proxy uncertainty.
