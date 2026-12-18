"""Closed-form density of Lyapunov exponents for Xi = xi0*I at N = infinity (bottom_exponent.md section 4).

    gamma(kappa) = sigma_H^2 eps + D (alpha - eps) / (2 (1 - alpha^2)),   eps = 1 - kappa,
    alpha in (eps, 1):   4 t^2 alpha (1 - alpha^2)^2 = (alpha - eps)(1 - eps alpha),   t = xi0/D.
Also: the in-gap exponent at energy E (section 6), and the mean-field crossover function f_sc.
"""
import numpy as np
from scipy.optimize import brentq


def alpha(eps, t):
    f = lambda a: 4 * t * t * a * (1 - a * a) ** 2 - (a - eps) * (1 - eps * a)
    # f(eps) > 0, f(1) < 0; the relevant root is the largest one below 1 that connects to alpha -> 1 as eps -> 1
    xs = np.linspace(eps, 1, 20001)[1:-1]; v = f(xs); i = np.where(np.sign(v[:-1]) != np.sign(v[1:]))[0]
    return brentq(f, xs[i[-1]], xs[i[-1] + 1], xtol=1e-15)


def gamma(kappa, t, sH2=1.0, D=1.0):
    eps = 1 - kappa; a = alpha(eps, t)
    return sH2 * eps + D * (a - eps) / (2 * (1 - a * a))


def f_sc(x):
    """mean-field crossover: N^(1/3) gamma_N / D at xi0/D = 1/2 + x N^(-2/3):  32 f^3 - 16 x f - 1 = 0."""
    r = np.roots([32, 0, -16 * x, -1]); r = r[np.abs(r.imag) < 1e-9].real
    return r.max()


def g_of_E(xi0, E, D=1.0):
    """in-gap exponent at energy E for Xi = xi0*I: z (1 - (D/2)/sqrt(xi0^2 - z^2)) = E, g^2 = r^2 - D xi0^2/(2 r)."""
    r_edge = (D * xi0 ** 2 / 2) ** (1 / 3); z_edge = np.sqrt(max(xi0 ** 2 - r_edge ** 2, 0))
    Eg = z_edge * (1 - D / (2 * r_edge))
    if E >= Eg: return Eg, None
    z = brentq(lambda z: z * (1 - D / 2 / np.sqrt(xi0 ** 2 - z * z)) - E, 0, z_edge); r = np.sqrt(xi0 ** 2 - z * z)
    return Eg, np.sqrt(r * r - D * xi0 ** 2 / (2 * r))


if __name__ == "__main__":
    print("end points: t=1  gamma(0+)=%.5f (exact 1.78078)  gamma(1-)=%.5f (exact 0.70711)" % (gamma(1e-6, 1.0), gamma(1 - 1e-9, 1.0)))
    print("crossover predictions, gamma_N ~ gamma(kappa = 1 - 1/2N):")
    for N in (16, 32, 64, 128):
        for x in (-1.5, -0.75, 0, 0.75, 1.5):
            t = 0.5 + x * N ** (-2 / 3)
            print("  N=%3d x=%5.2f xi0=%.4f  N^(1/3)*gamma(1-1/2N) = %.4f   f_sc(x) = %.4f" % (N, x, t, N ** (1 / 3) * gamma(1 - 1 / (2 * N), t), f_sc(x)))
    print("energy:")
    for xi0, E in ((1, 0), (1, .1), (1, .2), (1, .3), (.75, .05), (.75, .15)):
        print("  xi0=%.2f E=%.2f  E_gap=%.4f  g=%s" % ((xi0, E) + g_of_E(xi0, E)))
