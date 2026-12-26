"""
Reproduce every figure and number of the paper:   python run_all.py
Outputs: figures/*.pdf (+png), results/results.json
"""
import json, os, time, math
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
from scipy.stats import qmc, spearmanr

import model as m

os.makedirs("figures", exist_ok=True)
os.makedirs("results", exist_ok=True)
plt.rcParams.update({"font.size": 8, "axes.labelsize": 8, "legend.fontsize": 7,
                     "xtick.labelsize": 7, "ytick.labelsize": 7, "axes.titlesize": 8,
                     "figure.dpi": 150, "savefig.bbox": "tight"})
P = m.PARAMS
RES = {"params": P, "RT_kcal_mol": m.RT}
COL = {"WT": "#1f4e9c", "L28R": "#d95f02", "D27E": "#1b9e77"}


def save(fig, name):
    fig.savefig(f"figures/{name}.pdf")
    fig.savefig(f"figures/{name}.png", dpi=300)
    plt.close(fig)


# ============================================================ A2: bifurcation
variants = list(m.DDG)
tab = {}
for v in variants:
    q = m.variant_params(v)
    u1 = m.u_transcritical(q)
    u2, nm = m.u_saddle_node(q)
    tab[v] = dict(ddG=m.DDG[v], fold_IC50=q["IC50"] / P["IC50"], IC50=q["IC50"],
                  u_TC=u1, u_SN=u2, n_at_SN=nm)
RES["variants"] = tab

import csv
import baseline as bl
kin = {r["variant"]: r for r in csv.DictReader(open("data/dhfr_kinetics.csv"))}
# Matched WT reference from the same experimental source for each variant.
# P21L is from Cammarata et al. (2017); the other mutants use Tamer et al. (2019),
# as reproduced in Cetin et al. (2025), Table 2.
obs_fold = {v: float(kin[v]["Ki_nM"]) / float(kin[v]["WT_Ki_nM"]) for v in kin}
def lit_params(v):
    q = dict(P); q["IC50"] = P["IC50"] * obs_fold[v]; return q
tab_lit = {}
for v in variants:
    a, b = m.u_saddle_node(lit_params(v))
    tab_lit[v] = dict(fold=obs_fold[v], u_TC=m.u_transcritical(lit_params(v)), u_SN=a, n_at_SN=b)
RES["variants_lit"] = tab_lit

# numerical confirmation (A6): bisection on solve_ivp outcomes
for v in ["WT", "L28R", "D27E"]:
    q = m.variant_params(v)
    u1, u2 = tab[v]["u_TC"], tab[v]["u_SN"]
    tab[v]["u_TC_sim"] = m.bisect_sim(lambda u: m.grows_from_small(u, q), 0.5 * u1, 1.5 * u1)
    tab[v]["u_SN_sim"] = m.bisect_sim(lambda u: m.survives(u, q), 1.001 * u1, 1.5 * u2)
    tab[v]["relerr_TC"] = abs(tab[v]["u_TC_sim"] - u1) / u1
    tab[v]["relerr_SN"] = abs(tab[v]["u_SN_sim"] - u2) / u2
    print(f"{v:5s} TC analytic {u1:.5f} sim {tab[v]['u_TC_sim']:.5f} | "
          f"SN analytic {u2:.5f} sim {tab[v]['u_SN_sim']:.5f}")

# ---- Fig: model diagram (A1)
fig, ax = plt.subplots(figsize=(3.45, 2.5)); ax.axis("off"); ax.set_xlim(0, 10); ax.set_ylim(0, 7.4)
def box(x, y, w, h, txt, fc):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.08", fc=fc, ec="k", lw=0.8))
    ax.text(x + w / 2, y + h / 2, txt, ha="center", va="center", fontsize=7)
def arrow(a, b, style="-|>"):
    ax.add_patch(FancyArrowPatch(a, b, arrowstyle=style, mutation_scale=8, lw=0.9, color="k", shrinkA=0, shrinkB=0))
box(0.1, 5.0, 2.6, 1.3, "dosing\n$u$", "#f2f2f2")
box(3.9, 5.0, 2.8, 1.3, "free drug\n$C$ (TMP)", "#fde9d9")
box(3.9, 0.8, 2.8, 1.3, "bacteria\n$n=N/K$", "#e2f0d9")
box(0.1, 2.2, 3.0, 1.5, "DHFR variant\n$\\mathrm{IC}_{50}=\\phi\\,\\mathrm{IC}_{50}^{WT}$", "#fff2cc")
arrow((2.8, 5.65), (3.8, 5.65)); ax.text(3.3, 6.0, "supply", fontsize=6.5, ha="center")
arrow((6.8, 5.65), (9.0, 5.65)); ax.text(7.9, 6.0, "clearance $\\lambda C$", fontsize=6.5, ha="center")
arrow((4.7, 4.95), (4.7, 2.2), style="-[")           # inhibition of bacteria by drug
ax.text(4.55, 4.1, "kill $dH(C)$", fontsize=6.5, ha="right")
arrow((5.9, 2.2), (5.9, 4.95))                        # drug depletion by cells
ax.text(6.05, 3.4, "uptake\n$\\kappa nC$", fontsize=6.5, ha="left", va="center")
arrow((3.15, 2.95), (4.62, 2.95)); ax.text(3.9, 3.15, "sets IC$_{50}$", fontsize=6.0, ha="center")
arrow((2.9, 1.45), (3.8, 1.45)); ax.text(1.5, 1.45, "growth $rn(1-n)$", fontsize=6.5, ha="center", va="center")
save(fig, "fig1_model_diagram")

# ============================================================ A4: phase portraits
u_demo = np.sqrt(tab_lit["WT"]["u_TC"] * tab_lit["L28R"]["u_TC"])  # WT bistable, L28R monostable
RES["u_demo"] = u_demo
fig, axs = plt.subplots(1, 2, figsize=(7.0, 3.0), sharey=True)
def _ic(n0, q): return (n0, u_demo / (q['lam'] + q['kap'] * n0))   # drug already at quasi-steady level
ic_n = [0.02, 0.10, 0.45, 0.90]
extra = [(0.95, 0.15)]
tcol = plt.cm.viridis(np.linspace(0.05, 0.85, len(ic_n) + len(extra)))
RES["fixed_points_at_u_demo"] = {}
for ax, v in zip(axs, ["WT", "L28R"]):
    q = lit_params(v)
    nn = np.linspace(0, 1.05, 40); CC = np.linspace(0, 1.05 * u_demo / q["lam"], 40)
    NN, CCg = np.meshgrid(nn, CC)
    dn = q["r"] * NN * (1 - NN) - q["d"] * NN * m.hill(CCg, q["IC50"], q["h"])
    dC = u_demo - q["kap"] * NN * CCg - q["lam"] * CCg
    sp = np.hypot(dn / 1.0, dC / (u_demo / q["lam"]))
    ax.streamplot(nn, CC, dn, dC, color="0.75", density=1.1, linewidth=0.5, arrowsize=0.6)
    ng = np.linspace(1e-4, 1 - 1e-4, 800)
    ax.plot(ng, m.C_of_n(ng, q), "r-", lw=1.1, label="$\\dot n=0$ (n>0)")
    ax.axvline(0, color="r", ls=":", lw=1.1, label="$n=0$")
    ax.plot(nn, u_demo / (q["lam"] + q["kap"] * nn), "b--", lw=1.1, label="$\\dot C=0$")
    for k, y0 in enumerate([_ic(a, q) for a in ic_n] + extra):
        s = m.simulate(u_demo, q, y0, 60, n_eval=1500)
        ax.plot(s.y[0], s.y[1], color=tcol[k], lw=1.2)
        ax.plot(*y0, "o", ms=2.5, color=tcol[k])
    info = []
    for (n, C) in m.fixed_points(u_demo, q):
        c = m.classify(n, C, q)
        info.append(dict(n=n, C=C, kind=c["kind"], eig=[complex(e).real for e in c["eig"]]))
        ax.plot(n, C, "ko", ms=6, mfc="k" if c["stable"] else "w", mew=1.2, zorder=5)
    RES["fixed_points_at_u_demo"][v] = info
    ax.set_xlim(-0.02, 1.05); ax.set_ylim(0, 1.05 * u_demo / q["lam"])
    ax.set_xlabel("relative density $n$ [-]")
    ax.set_title(f"{v}: IC$_{{50}}$={q['IC50']:.2f} µg/mL, $u$={u_demo:.3f} µg/mL/h")
axs[0].set_ylabel("free drug $C$ [µg/mL]")
axs[0].legend(loc="upper right", frameon=False)
axs[0].plot([], [], "ko", mfc="k", label="stable"); axs[0].plot([], [], "ko", mfc="w", label="unstable/saddle")
axs[0].legend(loc="upper right", frameon=False)
save(fig, "fig2_phase_portraits")

# ============================================================ A3/A5: bifurcation figure
fig, axs = plt.subplots(1, 3, figsize=(7.0, 2.5))
def plot_branch(ax, q, color, label):
    ns, us, st, tr, de = m.branch(q)
    ns = np.r_[ns, 1.0]; us = np.r_[us, 0.0]; st = np.r_[st, True]
    for flag, ls in [(True, "-"), (False, "--")]:
        mask = st == flag
        # split into contiguous segments
        idx = np.where(mask)[0]
        if len(idx) == 0: continue
        for seg in np.split(idx, np.where(np.diff(idx) > 1)[0] + 1):
            ax.plot(us[seg], ns[seg], ls, color=color, lw=1.3)
    u1 = m.u_transcritical(q); umax = max(us.max(), u1) * 1.15
    ax.plot([0, u1], [0, 0], "--", color=color, lw=1.3)
    ax.plot([u1, umax], [0, 0], "-", color=color, lw=1.3)
    return u1, umax
q = m.variant_params("WT")
u1, umax = plot_branch(axs[0], q, COL["WT"], None)
u2 = tab["WT"]["u_SN"]
axs[0].plot(u1, 0, "s", color="k", ms=5, label="transcritical")
axs[0].plot(u2, tab["WT"]["n_at_SN"], "D", color="k", ms=5, label="saddle-node")
axs[0].plot([], [], "-", color="k", label="stable"); axs[0].plot([], [], "--", color="k", label="unstable")
axs[0].axvspan(u1, u2, color="0.9", zorder=0)
axs[0].set_xlim(0, 1.15 * u2); axs[0].set_title("(a) WT"); axs[0].legend(loc="center right", frameon=False)
axs[0].set_ylabel("equilibrium density $n^*$ [-]")
for v in ["WT", "D27E", "L28R"]:
    qv = lit_params(v); plot_branch(axs[1], qv, COL[v], None)
    axs[1].plot(tab_lit[v]["u_TC"], 0, "s", color=COL[v], ms=4)
    axs[1].plot(tab_lit[v]["u_SN"], tab_lit[v]["n_at_SN"], "D", color=COL[v], ms=4)
    axs[1].plot([], [], "-", color=COL[v], label=f"{v} (×{tab_lit[v]['fold']:.1f})")
axs[1].set_xlim(0, 1.15 * tab_lit["L28R"]["u_SN"]); axs[1].set_title("(b) variants"); axs[1].legend(frameon=False)
# baseline without drug depletion
qb = dict(m.PARAMS); qb["kap"] = 0.0
ucrit = m.u_transcritical(qb); uu = np.linspace(0, 1.2 * tab["WT"]["u_SN"], 6000)
nb = np.where(uu < ucrit, 1 - qb["d"] * m.hill(uu / qb["lam"], qb["IC50"], qb["h"]) / qb["r"], 0.0)
nb = np.clip(nb, 0, 1)
axs[2].plot(uu[uu < ucrit], nb[uu < ucrit], "-", color="0.3", lw=1.3)
axs[2].plot(uu[uu >= ucrit], 0 * uu[uu >= ucrit], "-", color="0.3", lw=1.3)
axs[2].plot(ucrit, 0, "s", color="k", ms=5)
axs[2].set_xlim(0, 1.15 * tab["WT"]["u_SN"]); axs[2].set_title("(c) baseline, $\\kappa=0$")
RES["baseline_u_TC"] = ucrit
for a in axs:
    a.set_xlabel("dosing rate $u$ [µg/mL/h]"); a.set_ylim(-0.03, 1.05)
for a in axs[1:]: a.set_yticklabels([])
save(fig, "fig3_bifurcation")

# trace-determinant classification along the WT equilibrium branch
ns, us, st, tr, de = m.branch(m.variant_params("WT"))
fig, ax = plt.subplots(figsize=(3.45, 2.6))
tt = np.linspace(tr.min() * 1.1, max(tr.max(), 0.1) * 1.1 + 0.1, 300)
ax.plot(tt, tt**2 / 4, "k-", lw=0.8); ax.axhline(0, color="k", lw=0.8); ax.axvline(0, color="k", lw=0.8)
sc = ax.scatter(tr, de, c=ns, s=4, cmap="viridis"); plt.colorbar(sc, label="$n^*$")
ax.set_xlabel("trace $\\tau$ [1/h]"); ax.set_ylabel("determinant $\\Delta$ [1/h$^2$]")
ax.text(0.03, 0.92, "$\\Delta<0$: saddle", transform=ax.transAxes, fontsize=6.5, va="top")
ax.text(0.97, 0.92, "$\\tau^2=4\\Delta$", transform=ax.transAxes, fontsize=6.5, ha="right", va="top")
ax.set_ylim(min(de.min() * 1.2, -0.1), max(de.max() * 1.1, 1))
save(fig, "fig4_trace_det")
RES["branch_stability"] = dict(max_stable_n_min=float(ns[st].min()), min_unstable_n=float(ns[~st].min()) if (~st).any() else None)

# ============================================================ A6: convergence
um = 0.5 * (tab["WT"]["u_TC"] + tab["WT"]["u_SN"])
q = m.variant_params("WT"); y0 = [0.5, 0.5]; T = 40.0
ref = m.simulate(um, q, y0, T, method="DOP853", rtol=1e-13, atol=1e-15).y[:, -1]
rt = 10.0 ** -np.arange(3, 12)
fig, ax = plt.subplots(figsize=(3.45, 2.5)); conv = {}
for meth, mk in [("RK45", "o"), ("LSODA", "s"), ("Radau", "^")]:
    err, nfev = [], []
    for r_ in rt:
        s = m.simulate(um, q, y0, T, method=meth, rtol=r_, atol=1e-3 * r_)
        err.append(max(np.abs(s.y[:, -1] - ref).max(), 1e-17)); nfev.append(s.nfev)
    ax.loglog(rt, err, mk + "-", ms=3, lw=0.9, label=meth)
    conv[meth] = dict(rtol=rt.tolist(), err=err, nfev=nfev)
ax.set_xlabel("relative tolerance"); ax.set_ylabel("final-state error"); ax.legend(frameon=False)
ax.invert_xaxis(); save(fig, "fig5_convergence"); RES["convergence"] = conv
# equilibrium reached vs analytic
s = m.simulate(um, q, [0.9, 0.1], 400, rtol=1e-10, atol=1e-13).y[:, -1]
nb_ = [p for p in m.fixed_points(um, q) if p[0] > 0.5][0]
RES["equilibrium_check"] = dict(sim=s.tolist(), analytic=list(nb_), abs_err=float(np.abs(s - np.array(nb_)).max()))

# ============================================================ Q6: sensitivity
def crit(pp):
    return m.u_saddle_node(pp, ng=4001)[0], m.u_transcritical(pp)
base_u2 = crit(P)[0]
names = ["r", "d", "h", "IC50", "lam", "kap"]
tor = {}
for k in names:
    out = []
    for f in (0.8, 1.2):
        pp = dict(P); pp[k] *= f; out.append(crit(pp)[0])
    tor[k] = out
fig, axs = plt.subplots(1, 2, figsize=(7.0, 2.4))
y = np.arange(len(names))
for i, k in enumerate(names):
    lo, hi = (tor[k][0] / base_u2 - 1) * 100, (tor[k][1] / base_u2 - 1) * 100
    axs[0].barh(i, lo, color="#7fa6d6"); axs[0].barh(i, hi, color="#e6a15c")
axs[0].set_yticks(y); axs[0].set_yticklabels(names); axs[0].axvline(0, color="k", lw=0.6)
axs[0].set_xlabel("change in $u_{SN}$ for ±20% in parameter [%]")
axs[0].set_title("(a) one-at-a-time (blue: −20%, orange: +20%)")
N = 2000
bounds = dict(r=(0.5, 1.5), d_over_r=(1.5, 5), h=(2, 6), lam=(0.25, 1.0), kap=(5, 20), ddG=(0, 1.8))
smp = qmc.scale(qmc.LatinHypercube(d=len(bounds), seed=1).random(N),
                [b[0] for b in bounds.values()], [b[1] for b in bounds.values()])
U2, WID = [], []
for row in smp:
    pp = dict(P); pp["r"] = row[0]; pp["d"] = row[0] * row[1]; pp["h"] = row[2]
    pp["lam"] = row[3]; pp["kap"] = row[4]; pp["IC50"] = P["IC50"] * np.exp(row[5] / m.RT)
    a, b = crit(pp); U2.append(a); WID.append(a / b if np.isfinite(a) else np.nan)
U2, WID = np.array(U2), np.array(WID); ok = np.isfinite(U2)
rho = {k: float(spearmanr(smp[ok, i], np.log(U2[ok]))[0]) for i, k in enumerate(bounds)}
axs[1].barh(["$r$","$d/r$","$h$","$\\lambda$","$\\kappa$","$\\Delta\\Delta G$"], list(rho.values()), color="#5b9a68"); axs[1].axvline(0, color="k", lw=0.6)
axs[1].set_xlabel("Spearman $\\rho$ with $\\ln u_{SN}$ (LHS, $N$=2000)")
axs[1].set_title(f"(b) global (bistable in {100 * ok.mean():.0f}% of samples)")
save(fig, "fig6_sensitivity")
RES["sensitivity"] = dict(oat_pct={k: [(x / base_u2 - 1) * 100 for x in v] for k, v in tor.items()},
                          spearman=rho, frac_bistable=float(ok.mean()))

# ============================================================ Q5: validation (docking vs literature Ki)
# Primary docking validation uses the five variants sharing one biochemical dataset.
# P21L is presented separately because its matched WT reference is from another study.
vs = [v for v in variants if v not in ("WT", "P21L")]
pred = np.array([tab[v]["fold_IC50"] for v in vs]); obs = np.array([obs_fold[v] for v in vs])
rho_v, p_v = spearmanr(pred, obs)
l2 = np.log2(pred / obs)
p_exact = (2.0 / math.factorial(len(vs))) if abs(float(rho_v) - 1.0) < 1e-12 else None
RES["validation"] = dict(variants=vs, pred_fold=pred.tolist(), obs_fold=obs.tolist(),
                         spearman_rho=float(rho_v), p_asymptotic=float(p_v), p_exact_two_sided=p_exact,
                         mean_log2_error=float(np.mean(l2)), geometric_mean_underestimation=float(2**(-np.mean(l2))),
                         log2_error=l2.tolist(), rmse_log2=float(np.sqrt(np.mean(l2**2))),
                         ddG_obs_kcal=(m.RT * np.log(obs)).tolist(), ddG_dock_kcal=[m.DDG[v] for v in vs])
fig, ax = plt.subplots(figsize=(3.45, 3.0))
ax.loglog([0.5, 20], [0.5, 20], "k--", lw=0.7)
ax.scatter(obs, pred, s=14, color="#d95f02")
for v, a, b in zip(vs, obs, pred): ax.annotate(v, (a, b), textcoords="offset points", xytext=(3, 3), fontsize=6.5)
ax.set_xlabel("literature $K_i$ fold-change vs WT"); ax.set_ylabel("docking-predicted fold-change")
ax.set_title(f"Spearman $\\rho$={rho_v:.2f} ($n$={len(vs)})")
save(fig, "fig7_validation")
print(f"validation: Spearman {rho_v:.3f}, RMSE log2 {RES['validation']['rmse_log2']:.2f}")

# ============================================================ Q7: enzyme-level baseline
V = bl.load(); Fcal = bl.calibrate_F(V)
Iscan = np.linspace(0, 0.2, 201); base = {}
fig, axs = plt.subplots(1, 2, figsize=(7.0, 2.4))
maxre = -np.inf
for v, c in [("WT", COL["WT"]), ("D27E", COL["D27E"]), ("L28R", COL["L28R"])]:
    ys, ev1, ev2 = [], [], []
    for I in Iscan:
        x, y = bl.equilibrium(V[v], I, Fcal); ys.append(y)
        e = np.linalg.eigvals(bl.jacobian(V[v], I, x)); maxre = max(maxre, e.real.max())
        ev1.append(e.real.min()); ev2.append(e.real.max())
    ys = np.array(ys); axs[0].plot(Iscan, ys, color=c, label=v)
    axs[1].plot(Iscan, ev1, "-", color=c); axs[1].plot(Iscan, ev2, "--", color=c)
    base[v] = dict(y_eq_I0=float(ys[0]), y_eq_Imax=float(ys[-1]))
axs[0].set_xlabel("TMP [µM]"); axs[0].set_ylabel("reduced-folate pool $y^*$ [µM]"); axs[0].legend(frameon=False)
axs[0].set_title("(a) baseline equilibrium (single, stable)")
axs[1].set_xlabel("TMP [µM]"); axs[1].set_ylabel("Re $\\lambda$ [1/min]"); axs[1].set_title("(b) eigenvalues, all negative")
fig.subplots_adjust(wspace=0.35); save(fig, "fig8_baseline")
RES["baseline"] = dict(F_cal=Fcal, max_real_eigenvalue=float(maxre), variants=base)
print("baseline: max Re(lambda) over scan =", maxre)

json.dump(RES, open("results/results.json", "w"), indent=2, default=float)
print("done; critical doses:")
for v in variants:
    print(f"{v:6s} fold={tab[v]['fold_IC50']:.2f}  u_TC={tab[v]['u_TC']:.4f}  u_SN={tab[v]['u_SN']:.4f}")
