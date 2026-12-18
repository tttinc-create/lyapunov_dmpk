"""k=1 check of the DMPK + coherent coupling + forward-scattering prediction.

Projective (Ito) dynamics of the unit vector w=(a,b) in C^N (+) C^N:
    dw = Q (S w dL + dX w),  then renormalise,
with dX = dH + dA, dH = [[0,dB],[dB^+,0]], dA = diag(dalpha, dbeta).
E|dB_ij|^2 = sH2/N dL, dalpha,dbeta anti-Hermitian with E|.|^2 = sA2/N dL.
dX w is sampled exactly (O(N) per step).

Predictions (large N, D = sH2 + sA2):
    <w^+ S w>  -> max(a_*, xi) - D/2
    |u^+ w|^2  -> max(1 - (D/2) G_nu(xi), 0)

Usage:  python check_sigmaA.py N CASE
    CASE = 0..5 indexes (coupling, sigma_A^2) in the order
    (rank-one xi=2, rank-one xi=0.8, bulk U[0,1] + outlier xi=2) x (sA2=0, sA2=1),
    always with sH2 = 1.  Each case takes a few minutes; run them in parallel.
Needs numpy and scipy.
"""
import sys
import numpy as np
from scipy.optimize import brentq

rng = np.random.default_rng(1)


def cn(shape):
    return (rng.standard_normal(shape) + 1j * rng.standard_normal(shape)) / np.sqrt(2)


def run(s, sH2, sA2, R=32, dt=4e-3, L=200.0, burn=40.0):
    N = len(s)
    cH, cA = sH2 / N, sA2 / N
    w = cn((R, 2 * N))
    w /= np.linalg.norm(w, axis=1, keepdims=True)
    nsteps, nburn = int(L / dt), int(burn / dt)
    accC = accO = 0.0
    cnt = 0
    eps = 1e-300
    for t in range(nsteps):
        a, b = w[:, :N], w[:, N:]
        na = np.linalg.norm(a, axis=1, keepdims=True)
        nb = np.linalg.norm(b, axis=1, keepdims=True)
        ah, bh = a / (na + eps), b / (nb + eps)
        # dB b and dB^+ a  (share one scalar: ah^+ g1 = conj(bh^+ g2))
        g1 = cn((R, N))
        z = np.sum(ah.conj() * g1, axis=1, keepdims=True)
        g2p = cn((R, N))
        g2 = g2p - bh * np.sum(bh.conj() * g2p, axis=1, keepdims=True) + z.conj() * bh
        yH_p = np.sqrt(cH * dt) * nb * g1
        yH_m = np.sqrt(cH * dt) * na * g2

        # dalpha a, dbeta b
        def antiherm(vh, nv):
            x = rng.standard_normal((R, 1))
            h = cn((R, N))
            h = h - vh * np.sum(vh.conj() * h, axis=1, keepdims=True)
            return np.sqrt(cA * dt) * nv * (1j * x * vh + h)

        y = np.concatenate([yH_p + antiherm(ah, na), yH_m + antiherm(bh, nb)], axis=1)
        Sw = np.concatenate([s * b, s * a], axis=1)  # Xi real diagonal
        inc = Sw * dt + y
        inc = inc - w * np.sum(w.conj() * inc, axis=1, keepdims=True)
        w = w + inc
        w /= np.linalg.norm(w, axis=1, keepdims=True)
        if t >= nburn:
            a, b = w[:, :N], w[:, N:]
            accC += np.mean(2 * np.real(np.sum(a.conj() * s * b, axis=1)))
            accO += np.mean(np.abs(a[:, 0] + b[:, 0]) ** 2 / 2)
            cnt += 1
    return accC / cnt, accO / cnt


def predict(G, b, xi, D):
    # a_* = G^{-1}(2/D) above b, or b if G(b+) <= 2/D
    if G(b + 1e-12) > 2 / D:
        astar = brentq(lambda z: G(z) - 2 / D, b + 1e-12, 1e3)
    else:
        astar = b
    h = max(astar, xi)
    ov = max(1 - D / 2 * G(xi), 0.0) if xi > astar else 0.0
    return h - D / 2, ov


if __name__ == "__main__":
    N = int(sys.argv[1]) if len(sys.argv) > 1 else 400
    G0 = lambda z: 1 / z                                   # nu = delta_0
    Gu = lambda z: 0.5 * np.log((z + 1) / (z - 1))         # nu = uniform[-1,1]
    cases = []
    for xi in (2.0, 0.8):
        s = np.zeros(N); s[0] = xi
        cases.append(("rank-one", s, G0, 0.0, xi))
    s = np.concatenate([[2.0], np.linspace(0, 1, N - 1)])
    cases.append(("bulk U[0,1]", s, Gu, 1.0, 2.0))
    which = int(sys.argv[2])
    allc = [(c, p) for c in cases for p in ((1.0, 0.0), (1.0, 1.0))]
    for (name, s, G, b, xi), (sH2, sA2) in [allc[which]]:
        if True:
            D = sH2 + sA2
            C, O = run(s, sH2, sA2)
            pC, pO = predict(G, b, xi, D)
            print(f"{name:12s} xi={xi} sH2={sH2} sA2={sA2}:  <wSw>={C:.3f} (pred {pC:.3f})   overlap={O:.3f} (pred {pO:.3f})", flush=True)
