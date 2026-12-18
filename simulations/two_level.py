"""Bottom exponent for a two-level coupling Xi = diag(xa (N/2 channels), xb (N/2 channels)).

Class A, sigma_A = 0, noise normalised as in bottom_exponent.py. Tests the conjectured
large-N bottom formula for anisotropic Xi (bottom_exponent.md).
Usage: OMP_NUM_THREADS=1 python two_level.py OUT.json xa:xb[,xa:xb...] [N,N,...]
"""
import json, os, sys, time
from multiprocessing import Pool
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import cartan_classes as cc
from cartan_classes import Noise, make_class, expm_taylor, calibrate


def run(args):
    xa, xb, N, dt, T, burn, seed = args
    rng = np.random.default_rng(seed); n = 2 * N
    proj, _ = make_class("A", n); cc.CLASSES["A"] = (cc.CLASSES["A"][0], n)
    lp1, _, _ = calibrate("A", rng)
    noise = Noise(proj, n, 1 / np.sqrt(lp1), 0.0, rng)
    xi = np.r_[np.full(N // 2, xa), np.full(N - N // 2, xb)]
    S = np.zeros((n, n), complex); S[:N, N:] = np.diag(xi); S[N:, :N] = np.diag(xi)
    half = expm_taylor(S * dt / 2, np.eye(n), 12)
    W = np.linalg.qr(rng.standard_normal((n, N)) + 1j * rng.standard_normal((n, N)))[0]
    ns, nb = int(T / dt), int(burn / dt)
    logs = np.zeros(N); cnt = 0; blocks = []; blk = np.zeros(N); bc = 0; t0 = time.time()
    for t in range(ns):
        W = half @ expm_taylor(noise.sample(dt), half @ W); W, R = np.linalg.qr(W)
        if t >= nb:
            l = np.log(np.abs(np.diag(R))); logs += l; cnt += 1; blk += l; bc += 1
            if bc * dt >= 50: blocks.append(blk / (bc * dt)); blk = np.zeros(N); bc = 0
    g = logs / (cnt * dt); B = np.array(blocks)
    err = B.std(axis=0, ddof=1) / np.sqrt(len(B))
    o = np.argsort(-g)
    return dict(xa=xa, xb=xb, N=N, gammas=g[o].tolist(), errs=err[o].tolist(), seconds=time.time() - t0)


if __name__ == "__main__":
    out = sys.argv[1]
    cases = [tuple(float(v) for v in c.split(":")) for c in sys.argv[2].split(",")]
    Ns = [int(v) for v in sys.argv[3].split(",")] if len(sys.argv) > 3 else [32, 64]
    jobs = [(xa, xb, N, 0.01, {16: 2000.0, 32: 1500.0, 64: 1000.0}.get(N, 600.0), 50.0, 100 + i)
            for i, (N, (xa, xb)) in enumerate((N, c) for N in sorted(Ns, reverse=True) for c in cases)]
    res = []
    with Pool(8) as pool:
        for r in pool.imap_unordered(run, jobs):
            res.append(r); g = r["gammas"]; e = r["errs"]
            print(f"xi=({r['xa']},{r['xb']}) N={r['N']:3d}: g1={g[0]:.4f}  gN={g[-1]:.4f}+-{e[-1]:.4f}  "
                  f"N*gN={r['N']*g[-1]:.2f}  mean={np.mean(g):.4f}  [{r['seconds']:.0f}s]", flush=True)
            json.dump(res, open(out, "w"), indent=1)
