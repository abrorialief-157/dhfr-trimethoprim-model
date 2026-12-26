"""
Baseline (Q7): reduced enzyme-level DHF / reduced-folate model (user's dhfr2.py).
    dx/dt = F - v(x) - kx x ,  dy/dt = v(x) - ky y ,  v = Vmax x / (Km (1+I/Ki) + x)
x does not depend on y, so J is lower-triangular: eigenvalues -(v'(x)+kx) and -ky < 0
for every variant and TMP level -> a single stable node, no bifurcation is possible.
Units: uM, min.
"""
import csv
import numpy as np
from scipy.optimize import brentq

COMMON = dict(Vmax=1.0, kx=0.05, ky=0.05, x_ref=2.86)


def load(path="data/dhfr_kinetics.csv"):
    return {r["variant"]: dict(Km=float(r["Km_uM"]), Ki=float(r["Ki_nM"]) * 1e-3)
            for r in csv.DictReader(open(path))}


def rate(x, I, Km, Ki, Vmax=COMMON["Vmax"]):
    return Vmax * x / (Km * (1 + I / Ki) + x)


def calibrate_F(V):
    wt = V["WT"]
    return rate(COMMON["x_ref"], 0.0, wt["Km"], wt["Ki"]) + COMMON["kx"] * COMMON["x_ref"]


def equilibrium(p, I, F):
    f = lambda x: rate(x, I, p["Km"], p["Ki"]) + COMMON["kx"] * x - F
    hi = 10.0
    while f(hi) < 0:
        hi *= 2
    x = brentq(f, 0.0, hi)
    return x, rate(x, I, p["Km"], p["Ki"]) / COMMON["ky"]


def jacobian(p, I, x):
    Kapp = p["Km"] * (1 + I / p["Ki"])
    dv = COMMON["Vmax"] * Kapp / (Kapp + x) ** 2
    return np.array([[-(dv + COMMON["kx"]), 0.0], [dv, -COMMON["ky"]]])
