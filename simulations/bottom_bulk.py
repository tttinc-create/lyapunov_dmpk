"""Bottom exponent and channel-resolved weights of the bottom vector for continuous bulk laws of Xi.

Xi = diag(xi_1..xi_N), xi_i = quantiles of a law nu_+. Class A, sigma_A = 0, noise as in bottom_exponent.py.
Records gamma_N, gamma_{N-1}, and for the bottom flag vector w_N the time-averaged weights
p_i^+-  on the S-eigenmodes (e_i; +-e_i)/sqrt(2).  Tests bottom_exponent.md section 10:
  N p_i^+- = (D/4)/(xi_i -+ g),   int dnu_+ xi/(xi^2-g^2) = 2/D,   gamma_N = g  (or xi_min if no root below it).
Usage: OMP_NUM_THREADS=1 python bottom_bulk.py OUT.npy [N] [T] [kind:lo:hi,...]
"""
import os, sys, numpy as np
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import cartan_classes as cc
from cartan_classes import Noise, make_class, expm_taylor, calibrate


def quantiles(law, N):
    q = (np.arange(N) + 0.5) / N
    kind, lo, hi = law
    if kind == "uniform":
        return lo + (hi - lo) * q
    if kind == "semicircle":           # on [lo, hi]
        x = np.linspace(-1, 1, 200001); cdf = 0.5 + (x * np.sqrt(1 - x * x) + np.arcsin(x)) / np.pi
        return (lo + hi) / 2 + (hi - lo) / 2 * np.interp(q, cdf, x)
    raise ValueError(kind)


def run(args):
    law, N, T, seed = args
    rng = np.random.default_rng(seed); n = 2 * N
    proj, _ = make_class("A", n); cc.CLASSES["A"] = (cc.CLASSES["A"][0], n)
    lp1, _, _ = calibrate("A", rng); noise = Noise(proj, n, 1 / np.sqrt(lp1), 0.0, rng)
    xi = quantiles(law, N)
    S = np.zeros((n, n), complex); S[:N, N:] = np.diag(xi); S[N:, :N] = np.diag(xi)
    dt = 0.01; half = expm_taylor(S * dt / 2, np.eye(n), 12)
    W = np.linalg.qr(rng.standard_normal((n, N)) + 1j * rng.standard_normal((n, N)))[0]
    logs = np.zeros(N); lc = 0; pb = np.zeros((2, N)); pt = np.zeros((2, N)); c = 0
    for t in range(int(T / dt)):
        W = half @ expm_taylor(noise.sample(dt), half @ W); W, R = np.linalg.qr(W)
        if t * dt < 50: continue
        logs += np.log(np.abs(np.diag(R))); lc += 1
        if t % 5 == 0:
            for acc, col in ((pb, N - 1), (pt, 0)):
                w = W[:, col]; acc[0] += np.abs(w[:N] + w[N:]) ** 2 / 2; acc[1] += np.abs(w[:N] - w[N:]) ** 2 / 2
            c += 1
    return dict(law=law, N=N, xi=xi, gammas=np.sort(logs / (lc * dt))[::-1], pb=pb / c, pt=pt / c)


if __name__ == "__main__":
    out = sys.argv[1]; N = int(sys.argv[2]) if len(sys.argv) > 2 else 64; T = float(sys.argv[3]) if len(sys.argv) > 3 else 600.0
    laws = [("uniform", 1.0, 3.0), ("semicircle", 0.6, 1.6), ("semicircle", 2.0, 4.0), ("uniform", 0.3, 2.0)]
    if len(sys.argv) > 4:       # e.g. uniform:0.35:0.8,semicircle:0.4:0.9
        laws = [(a.split(":")[0], float(a.split(":")[1]), float(a.split(":")[2])) for a in sys.argv[4].split(",")]
    with Pool(len(laws)) as p:
        res = p.map(run, [(l, N, T, 7 + i) for i, l in enumerate(laws)])
    np.save(out, res, allow_pickle=True)
