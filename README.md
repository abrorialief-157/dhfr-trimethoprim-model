# DHFR–trimethoprim population model paper package

Author: Achmad Abrori Alief Thaaha  
Student ID: 22/504808/TK/55227

## Contents
- `paper.pdf`: compiled IEEEtran manuscript.
- `latex/main.tex`: editable manuscript source.
- `latex/refs.bib`: 32 bibliography entries; all are cited in the manuscript.
- `latex/figures/`: PDF figures used by the manuscript.
- `kode/model.py`: two-state bacterial population / free-drug ODE and bifurcation calculations.
- `kode/baseline.py`: enzyme-level DHF / reduced-folate comparison model.
- `kode/run_all.py`: regenerates figures and numerical results.
- `kode/data/dhfr_kinetics.csv`: variant kinetic inputs and matched WT Ki references.
- `kode/data/docking_deltaS.csv`: docking-score differences transcribed from the project docking results.
- `kode/data/p21l_ic50_sensitivity.csv`: directly measured P21L/WT IC50 ratio used for the secondary sensitivity scenario.
- `kode/results/results.json`: regenerated numerical outputs.
- `REVISION_NOTES.md`: scientific corrections and remaining submission requirements.

## Reproduce the analysis
Install the requirements and run:

```bash
cd kode
python -m pip install -r requirements.txt
python run_all.py
```

The script regenerates the figure files and `results/results.json` in `kode/figures/` and `kode/results/`.

To compile the paper:

```bash
cd latex
pdflatex main.tex
bibtex main
pdflatex main.tex
pdflatex main.tex
```

## Important interpretation
- The population-model parameters `r`, `d`, `h`, `IC50_WT`, `lambda`, and `kappa` are illustrative. The model input `u` is not a clinical dose.
- The TMP-specific drug-depletion mechanism is a hypothesis; no TMP-specific inoculum-series experiment is included.
- The primary docking-vs-kinetics validation uses five variants from one biochemical dataset. P21L is reported separately because its matched WT Ki value comes from Cammarata et al. (2017).
- Cetin et al. (2025) reproduces previously reported biochemical values; the underlying measurements are attributed to Tamer et al. (2019).
- The enzyme baseline uses literature Km and Ki but assumed/calibrated Vmax, F, kx and ky.
- The archive still needs the full docking preparation and search-box settings from the original docking log for full reproducibility.
- No GitHub/Zenodo DOI or author email is fabricated. Add these only after the repository is deposited and the author chooses the correct contact address.


## Public repository

GitHub: https://github.com/abrorialief-157/dhfr-trimethoprim-model

The repository contains the manuscript source, Python scripts, input tables, generated figures, and numerical outputs. A DOI-backed Zenodo archive has not yet been created.
