# DHFR-TMP inoculum-effect model: phase-plane and bifurcation analysis

Reproduce every figure and number of the paper with one command:

    pip install -r requirements.txt
    python run_all.py

Outputs: `figures/*.pdf|png`, `results/results.json` (about 5 s).

## Files
- `model.py`    ODE, equilibrium curve u(n), Jacobian, closed-form bifurcation doses, simulation helpers
- `baseline.py` enzyme-level DHF/reduced-folate baseline (no bifurcation possible)
- `run_all.py`  figures, bisection checks, convergence, validation, sensitivity
- `data/dhfr_kinetics.csv` Km (uM) and Ki (nM) per variant. **Provenance must be verified** against
  Cetin et al. (2025) and Cammarata et al. (2017) before submission (P21L comes from a different study).

## Important caveats
- r, d, h, lambda, kappa and IC50(WT) are ILLUSTRATIVE, not calibrated.
- Docking inputs (Delta S, kcal/mol vs WT) come from the project docking report (Table 4).
- IC50 is assumed proportional to Ki (ignores Km and substrate concentration).
