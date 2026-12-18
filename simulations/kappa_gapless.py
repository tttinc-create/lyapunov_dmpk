"""1/N coefficient of the bottom exponent in the gapless phase:  N*gamma_N -> kappa.

Prediction (SCBA + diffuson, bottom_exponent.md):  kappa = 1/(2 eta^2 <r^-3>) + (sigma_H^2 - sigma_A^2)/4,
r_i = sqrt(xi_i^2 + eta^2),  (D/2) <1/r> = 1.   For Xi = xi0*I, D = 1, sigma_A = 0:  kappa = 1/(4(1-4 xi0^2)) + 1/4.
Usage: OMP_NUM_THREADS=1 python kappa_gapless.py OUT.npy T N:xi0[:ratio],...   ratio = sigma_A^2/sigma_H^2 (default 0)
xi0 may also be 'a+b' for a two-level Xi (half the channels each).
Long runs, several blocks, to get an error bar on gamma_N.
"""
import os, sys, numpy as np
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import cartan_classes as cc
from cartan_classes import Noise, make_class, expm_taylor, calibrate


def run(args):
    N, xi0, ratio, T, seed = args
    rng = np.random.default_rng(seed); n = 2 * N
    proj, _ = make_class("A", n); cc.CLASSES["A"] = (cc.CLASSES["A"][0], n)
    lp1, Dp, Dk = calibrate("A", rng); noise = Noise(proj, n, 1 / np.sqrt(lp1), np.sqrt(ratio * Dp / Dk / lp1), rng)
    S = np.zeros((n, n), complex); xs = [float(v) for v in str(xi0).split('+')]; xi = np.repeat(xs, N // len(xs))
    S[:N, N:] = np.diag(xi); S[N:, :N] = np.diag(xi)
    dt = 0.01; half = expm_taylor(S * dt / 2, np.eye(n), 12)
    W = np.linalg.qr(rng.standard_normal((n, N)) + 1j * rng.standard_normal((n, N)))[0]
    nb = 20; steps = int(T / dt / nb); blocks = np.zeros((nb, N))
    for t in range(int(50 / dt)):
        W = np.linalg.qr(half @ expm_taylor(noise.sample(dt), half @ W))[0]
    for b in range(nb):
        for t in range(steps):
            W, R = np.linalg.qr(half @ expm_taylor(noise.sample(dt), half @ W)); blocks[b] += np.log(np.abs(np.diag(R)))
    blocks /= steps * dt
    return dict(N=N, xi0=xi0, ratio=ratio, lp1=lp1, Dp=Dp, Dk=Dk, gN=blocks[:, -1].mean(), err=blocks[:, -1].std(ddof=1) / np.sqrt(nb), gammas=blocks.mean(0))


if __name__ == "__main__":
    out = sys.argv[1]; T = float(sys.argv[2])
    cases = [(int(a.split(":")[0]), a.split(":")[1], float(a.split(":")[2]) if a.count(":") > 1 else 0.0) for a in sys.argv[3].split(",")]
    with Pool(len(cases)) as p:
        res = p.map(run, [(N, x, q, T, 101 + i) for i, (N, x, q) in enumerate(cases)])
    np.save(out, res, allow_pickle=True)
    for r in res:
        print(r["N"], r["xi0"], r["ratio"], "gamma_N = %.4f +- %.4f" % (r["gN"], r["err"]), "N*gamma_N = %.3f +- %.3f" % (r["N"] * r["gN"], r["N"] * r["err"]), "lp1=%.4f Dp=%.4f Dk=%.4f" % (r["lp1"], r["Dp"], r["Dk"]))
