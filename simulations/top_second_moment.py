"""Exact second-moment exponent of dT = (S dt + dH + dA) T at finite N, against the top formula.

rho = E[T v v^+ T^+] obeys a closed linear ODE.  Its top eigenvalue Lambda_2 satisfies, at every N,
    Lambda_2 / 2 = sigma_H^2 - D/2 + a,      (1/2N) sum_s 1/(a - s) = 2/D,   s = +-xi_i,  a > xi_max.
By Jensen gamma_1 <= Lambda_2/2.  (bottom_exponent.md, Appendix D.5)
"""
import numpy as np
from scipy.optimize import brentq


def check(xi, sH2, sA2):
    N = len(xi); n = 2 * N; D = sH2 + sA2
    S = np.zeros((n, n)); S[:N, N:] = np.diag(xi); S[N:, :N] = np.diag(xi)
    gens = []
    for i in range(N):
        for j in range(N):
            for ph in (1, 1j):
                X = np.zeros((n, n), complex); X[i, N + j] = ph; X[N + j, i] = np.conj(ph); gens.append(np.sqrt(sH2 / N / 2) * X)
    for blk in (0, N):
        for i in range(N):
            for j in range(N):
                for ph in (1, 1j):
                    X = np.zeros((n, n), complex); X[blk + i, blk + j] = ph; X[blk + j, blk + i] -= np.conj(ph)
                    gens.append(np.sqrt(sA2 / N / 4) * X)
    I = np.eye(n); Mi = S + 0.5 * sum(X @ X for X in gens)                     # Ito drift
    Lop = np.kron(Mi, I) + np.kron(I, Mi.conj()) + sum(np.kron(X, X.conj()) for X in gens)
    lam = np.linalg.eigvals(Lop).real.max()
    s = np.r_[xi, -xi]; a = brentq(lambda a: np.mean(1 / (a - s)) - 2 / D, xi.max() + 1e-12, xi.max() + 10 * D + 10)
    return lam / 2, sH2 - D / 2 + a


if __name__ == "__main__":
    for xi, sH, sA in [([1.5, 1.5, 1.5], 1, 0), ([0.3, 1.0, 2.0], 1, 0), ([0.3, 1.0, 2.0], 1, 0.7), ([0.2, 0.2, 3.0, 3.0], 0.5, 1.3)]:
        print(xi, sH, sA, "Lambda_2/2 = %.10f   formula = %.10f" % check(np.array(xi), sH, sA))
