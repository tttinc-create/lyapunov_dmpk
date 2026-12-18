"""Compare bottom_bulk.py output with the section-10 formula, channel by channel."""
import sys, numpy as np
from scipy.optimize import brentq
res = np.load(sys.argv[1], allow_pickle=True)
for r in res:
    xi, N, g = r["xi"], r["N"], r["gammas"]; D = 1.0
    f = lambda q: np.mean(xi / (xi ** 2 - q * q)) - 2 / D
    edge = xi.min()
    if f(0) >= 0: gp, regime = 0.0, "gapless"
    elif f(edge * (1 - 1e-9)) < 0: gp, regime = edge, "pinned at xi_min"
    else: gp, regime = brentq(f, 0, edge * (1 - 1e-9)), "root below xi_min"
    # continuum version of the edge test (finite N always has a pole at xi_min)
    print(f"\n{r['law']}  N={N}:  E[1/xi]={np.mean(1/xi):.3f}   discrete-N root g={gp:.4f} ({regime})")
    print(f"   gamma_N = {g[-1]:.4f}, gamma_(N-1) = {g[-2]:.4f}, gamma_(N-2) = {g[-3]:.4f};   xi_min = {edge:.4f}, next = {np.sort(xi)[1]:.4f}")
    pp, pm = r["pb"]; m = pp + pm
    pred_p, pred_m = (D / 4 / N) / (xi - gp), (D / 4 / N) / (xi + gp)
    idx = np.linspace(0, N - 1, 8).astype(int)
    print("   xi_i            ", np.round(xi[idx], 3))
    print("   N p+  measured  ", np.round(N * pp[idx], 3)); print("   N p+  predicted ", np.round(N * pred_p[idx], 3))
    print("   N p-  measured  ", np.round(N * pm[idx], 3)); print("   N p-  predicted ", np.round(N * pred_m[idx], 3))
    # local Rayleigh quotient per channel, averaged in 4 groups of channels
    grp = np.array_split(np.arange(N), 4)
    print("   local quotient xi(p+ - p-)/(p+ + p-) in 4 channel groups:",
          np.round([np.sum(xi[k] * (pp[k] - pm[k])) / np.sum(m[k]) for k in grp], 3), f"  (prediction: all = {gp:.3f})")
    print(f"   sum of weights: measured {m.sum():.4f}; <w,S w> = {np.sum(xi*(pp-pm)):.4f}")
