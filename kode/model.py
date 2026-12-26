"""
Inoculum-effect model of trimethoprim (TMP) action on E. coli with DHFR variants.

State variables (non-dimensional population, drug):
    n = N/K   bacterial density relative to carrying capacity   [-]
    C         effective (free) drug concentration               [ug/mL]

    dn/dt = r n (1 - n) - d n H(C),      H(C) = C^h / (C^h + IC50^h)
    dC/dt = u - kap n C - lam C

Docking enters ONLY through IC50 of a variant:
    IC50_variant = IC50_WT * exp(ddG / RT),  ddG := Delta S_Vina (kcal/mol)
"""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq, minimize_scalar

R_KCAL = 0.0019872041        # kcal / (mol K)
T_BODY = 310.15              # K
RT = R_KCAL * T_BODY         # ~0.616 kcal/mol

# ILLUSTRATIVE parameter values. Replace with literature values (see README).
PARAMS = dict(
    r=1.0,      # 1/h      max net growth rate (logistic)
    d=3.0,      # 1/h      max drug-induced loss rate
    h=4.0,      # -        Hill coefficient of drug effect
    IC50=0.1,   # ug/mL    WT half-effect concentration
    lam=0.5,    # 1/h      drug clearance / degradation
    kap=10.0,   # 1/h      drug uptake/sequestration by a full population (n=1)
)

# Delta S (Vina, kcal/mol) vs WT from the docking report, Table 4
DDG = {"WT": 0.00, "L28R": 0.95, "P21L": 0.02, "W30R": -0.06,
       "A26T": -0.12, "D27E": 0.76, "F153S": 0.03}


def variant_params(name, base=PARAMS, ddg=None):
    p = dict(base)
    g = DDG[name] if ddg is None else ddg
    p["IC50"] = base["IC50"] * np.exp(g / RT)
    return p


# ---------------------------------------------------------------- dynamics
def hill(C, IC, h):
    C = np.maximum(C, 0.0)
    return C**h / (C**h + IC**h)


def dhill(C, IC, h):
    C = np.maximum(C, 0.0)
    return h * C**(h - 1) * IC**h / (C**h + IC**h) ** 2


def rhs(t, y, u, p):
    n, C = y
    H = hill(C, p["IC50"], p["h"])
    return [p["r"] * n * (1 - n) - p["d"] * n * H,
            u - p["kap"] * n * C - p["lam"] * C]


def jacobian(n, C, p):
    H = hill(C, p["IC50"], p["h"])
    dH = dhill(C, p["IC50"], p["h"])
    return np.array([[p["r"] * (1 - 2 * n) - p["d"] * H, -p["d"] * n * dH],
                     [-p["kap"] * C, -p["kap"] * n - p["lam"]]])


# ------------------------------------------------- equilibria (semi-analytic)
def C_of_n(n, p):
    """n-nullcline (n>0): r(1-n) = d H(C)  ->  C(n)."""
    rho = p["r"] * (1 - n) / p["d"]
    return p["IC50"] * (rho / (1 - rho)) ** (1 / p["h"])


def u_of_n(n, p):
    """Dose that makes (n, C(n)) an equilibrium: u = C(n) (lam + kap n)."""
    return C_of_n(n, p) * (p["lam"] + p["kap"] * n)


def u_transcritical(p):
    """Dose at which the extinct state n=0 changes stability."""
    return p["lam"] * p["IC50"] * (p["r"] / (p["d"] - p["r"])) ** (1 / p["h"])


def u_saddle_node(p, ng=20001):
    """Saddle-node dose = max_n u(n); nan if u(n) is monotone (no bistability)."""
    ns = np.linspace(1e-7, 1 - 1e-7, ng)
    un = u_of_n(ns, p)
    k = int(np.argmax(un))
    if k == 0 or un[k] <= u_transcritical(p) * (1 + 1e-9):
        return np.nan, np.nan
    lo, hi = ns[max(k - 1, 0)], ns[min(k + 1, ng - 1)]
    res = minimize_scalar(lambda x: -u_of_n(x, p), bounds=(lo, hi),
                          method="bounded", options=dict(xatol=1e-13))
    return float(-res.fun), float(res.x)


def fixed_points(u, p, ng=20001):
    pts = [(0.0, u / p["lam"])]
    ns = np.linspace(1e-9, 1 - 1e-9, ng)
    f = u_of_n(ns, p) - u
    idx = np.where(np.sign(f[:-1]) * np.sign(f[1:]) < 0)[0]
    for i in idx:
        n = brentq(lambda x: u_of_n(x, p) - u, ns[i], ns[i + 1], xtol=1e-14)
        pts.append((n, float(C_of_n(n, p))))
    return pts


def classify(n, C, p):
    J = jacobian(n, C, p)
    ev = np.linalg.eigvals(J)
    tr, det = np.trace(J), np.linalg.det(J)
    stable = bool(np.all(ev.real < 0))
    if det < 0:
        kind = "saddle"
    elif tr**2 - 4 * det >= 0:
        kind = "stable node" if stable else "unstable node"
    else:
        kind = "stable focus" if stable else "unstable focus"
    return dict(n=n, C=C, tr=tr, det=det, eig=ev, stable=stable, kind=kind)


def branch(p, ng=4000):
    """Equilibrium branch n in (0,1): u, n, stability flag, trace, det."""
    ns = np.linspace(1e-6, 1 - 1e-6, ng)
    us = u_of_n(ns, p)
    st, tr, de = [], [], []
    for n in ns:
        J = jacobian(n, C_of_n(n, p), p)
        st.append(np.all(np.linalg.eigvals(J).real < 0))
        tr.append(np.trace(J)); de.append(np.linalg.det(J))
    return ns, us, np.array(st), np.array(tr), np.array(de)


# -------------------------------------------------------------- simulation
def simulate(u, p, y0, T, method="LSODA", rtol=1e-9, atol=1e-12, n_eval=None):
    te = None if n_eval is None else np.linspace(0, T, n_eval)
    return solve_ivp(rhs, (0, T), y0, args=(u, p), method=method,
                     rtol=rtol, atol=atol, t_eval=te)


def survives(u, p, n0=0.9, T=4000.0):
    y0 = [n0, u / (p["lam"] + p["kap"] * n0)]
    return simulate(u, p, y0, T).y[0, -1] > 0.05


def grows_from_small(u, p, n0=1e-6, T=4000.0):
    sol = simulate(u, p, [n0, u / p["lam"]], T, rtol=1e-10, atol=1e-14)
    return np.log(max(sol.y[0, -1], 1e-300) / n0) > 0


def bisect_sim(fun, lo, hi, tol=1e-4):
    """fun(lo) != fun(hi); returns dose where fun flips (relative tol)."""
    flo = fun(lo)
    while (hi - lo) / hi > tol:
        mid = 0.5 * (lo + hi)
        if fun(mid) == flo:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)
