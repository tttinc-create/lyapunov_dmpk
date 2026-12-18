"""Density of Lyapunov exponents for Xi = xi0*I at N = infinity, from the saddle of S (bottom_exponent.md section 4).

In the variable u = (s - sqrt c)/Y in [0,1], Y = sqrt(4t^2+c) - sqrt(c), the saddle is a one-cut log-gas
    kappa * PV int sigma(u')/(u-u') du' + (1-kappa)/u + 2Y = 0   on [a, 1]   (hard edge at 1)
with resolvent  G(z) = -(1/kappa) [ (1-kappa)/z + 2Y - sqrt((z-a)/(z-1)) (2Y + B/z) ],  B = (1-kappa)/sqrt(a) = 1 - Y(1-a).
c is fixed by stationarity.  Then  R(kappa) = <Re Tr X>/N  and  gamma(kappa) = sigma_H^2 (1-kappa) + xi0 dR/dkappa.
"""
import numpy as np, json, sys
from scipy.optimize import brentq


def G(z, k, Y, a):
    B = (1 - k) / np.sqrt(a)
    return -(1 / k) * ((1 - k) / z + 2 * Y - np.sqrt((z - a) / (z - 1) + 0j) * (2 * Y + B / z))


def solve(k, t):
    """returns (a, c, R, residual of the c-stationarity).  c from the Brezin-Gross condition
    kappa <1/s> + (1-kappa)/sqrt(c) = 2  (the c-derivative of S is -(that/2 - 1)^2: a double root)."""
    def a_of(c):
        Y = np.sqrt(4 * t * t + c) - np.sqrt(c)
        f = lambda a: np.sqrt(a) * (1 - Y * (1 - a)) - (1 - k)
        return brentq(f, 1e-300, 1.0), Y
    def bg(c):
        a, Y = a_of(c); sc = np.sqrt(c)
        return k * (-(1 / Y) * G(-sc / Y, k, Y, a)).real + (1 - k) / sc - 2
    c = brentq(bg, 1e-14, 50.0, xtol=1e-16)
    a, Y = a_of(c); smax = np.sqrt(4 * t * t + c); sc = np.sqrt(c)
    e1 = (1 - a) / 2; e2 = 3 / 8 - a / 4 - a * a / 8; B = 1 - 2 * Y * e1; mu = (2 * Y * e2 + B * e1) / k
    stat = 2 * k * Y * mu + k * (2 - k) / 2 - 2 * smax * (1 - sc - (1 - k) ** 2 / (4 * sc))
    R = (2 * k * Y * mu + k * (2 - k) / 2) * 4 * t * t / (Y * smax) / (4 * t) - k * (2 - k) / (4 * t)
    return a, c, R, stat


def gamma_curve(t, ks, h=1e-4):
    res = []
    for k in ks:
        Rp, Rm = solve(k + h, t)[2], solve(k - h, t)[2]
        res.append((1 - k) + t * (Rp - Rm) / (2 * h))
    return np.array(res)


if __name__ == "__main__":
    for t in (0.25, 1.0):
        for k in (0.2, 0.6, 0.95):
            print(t, k, tuple(round(float(x), 8) for x in solve(k, t)))
    d = json.load(open("results_bottom.json"))
    ks = np.array([0.02, 0.1, 0.25, 0.5, 0.75, 0.9, 0.98])
    for t in (0.25, 0.5, 1.0, 2.0):
        g = gamma_curve(t, ks)
        row = [r for r in d if r["kind"] == "full" and abs(r["xi0"] - t) < 1e-9 and r["N"] == 64]
        sim = np.array(row[0]["gammas"]) if row else None
        print("t=%.2f" % t)
        print("  kappa   ", ks)
        print("  saddle  ", np.round(g, 4))
        if sim is not None:
            N = 64; print("  sim N=64", np.round(np.interp(ks * N, np.arange(N) + 0.5, sim), 4))
        a0 = 0.25 + np.sqrt(1 / 16 + t * t); print("  ends: gamma(0) should be", round(0.5 + a0, 4), " gamma(1):", round(np.sqrt(max(t * (t - .5), 0)), 4))
