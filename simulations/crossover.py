"""gamma_N for Xi = xi0*I at energy E, with the noise normalised exactly (sigma_H^2 = D = 1, sigma_A = 0).

Used for (i) the crossover at xi0 = D/2:  xi0 = 1/2 + x N^(-2/3),  N^(1/3) gamma_N -> f(x);
         (ii) the energy dependence: S -> S - i E Sigma.
Usage: OMP_NUM_THREADS=1 python crossover.py OUT.npy NPROC  N:xi0:E:T,...     (xi0 may be 'x=<value>')
"""
import os, sys, time, numpy as np
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import cartan_classes as cc
from cartan_classes import Noise, make_class, expm_taylor


def run(args):
    N, xi0, E, T, seed = args
    t0 = time.time(); rng = np.random.default_rng(seed); n = 2 * N
    proj, _ = make_class("A", n); cc.CLASSES["A"] = (cc.CLASSES["A"][0], n)
    probe = Noise(proj, n, 1.0, 0.0, rng)
    v = np.mean([np.mean(np.abs(probe.unit()[0][:N, N:]) ** 2) for _ in range(max(50, 6400 // N))])   # E|B_ij|^2 at sp = 1
    noise = Noise(proj, n, 1 / np.sqrt(v * N), 0.0, rng)                                               # sigma_H^2 = N E|B_ij|^2 = 1
    S = np.zeros((n, n), complex); S[:N, N:] = xi0 * np.eye(N); S[N:, :N] = xi0 * np.eye(N)
    S[:N, :N] = -1j * E * np.eye(N); S[N:, N:] = 1j * E * np.eye(N)
    dt = 0.01; half = expm_taylor(S * dt / 2, np.eye(n), 12)
    W = np.linalg.qr(rng.standard_normal((n, N)) + 1j * rng.standard_normal((n, N)))[0]
    nb = 20; steps = int(T / dt / nb); blocks = np.zeros((nb, N))
    for t in range(int(50 / dt)):
        W = np.linalg.qr(half @ expm_taylor(noise.sample(dt), half @ W))[0]
    for b in range(nb):
        for t in range(steps):
            W, R = np.linalg.qr(half @ expm_taylor(noise.sample(dt), half @ W)); blocks[b] += np.log(np.abs(np.diag(R)))
    blocks /= steps * dt
    g = np.sort(blocks.mean(0))[::-1]
    return dict(N=N, xi0=xi0, E=E, T=T, gN=blocks[:, -1].mean(), err=blocks[:, -1].std(ddof=1) / np.sqrt(nb), gammas=g, sec=time.time() - t0)


if __name__ == "__main__":
    out = sys.argv[1]; nproc = int(sys.argv[2]); cases = []
    for i, a in enumerate(sys.argv[3].split(",")):
        N, x, E, T = a.split(":"); N = int(N)
        xi0 = 0.5 + float(x[2:]) * N ** (-2 / 3) if x.startswith("x=") else float(x)
        cases.append((N, xi0, float(E), float(T), 500 + i))
    with Pool(nproc) as p:
        res = p.map(run, cases, chunksize=1)
    np.save(out, res, allow_pickle=True)
    for r in res:
        print("N=%d xi0=%.4f E=%.3f  gamma_N = %.4f +- %.4f   N^(1/3) gamma_N = %.4f  N gamma_N = %.3f  (%.0f s)" % (
            r["N"], r["xi0"], r["E"], r["gN"], r["err"], r["N"] ** (1 / 3) * r["gN"], r["N"] * r["gN"], r["sec"]))
