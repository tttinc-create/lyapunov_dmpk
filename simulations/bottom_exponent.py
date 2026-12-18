"""Smallest positive Lyapunov exponent gamma_N in unitary DMPK with coherent coupling.

dT = (S dt + o dX) T on U(N,N), S = [[0, Xi], [Xi^+, 0]], K-invariant backscattering
noise normalised to lam_p = sigma_H^2 = 1, no forward scattering (D = 1).
Computes the full positive spectrum (k = N) by QR and records gamma_1 and gamma_N.

Question: does gamma_N -> 0 like 1/N (gapless exponent density at 0, localisation
length ~ N) or stay O(1) (gap, localisation length independent of N)?

Couplings:
  full  : Xi = xi0 * I            (every channel Bragg coupled; nu = (delta_xi0 + delta_-xi0)/2)
  half  : Xi = xi0 * diag(1..1, 0..0)  (half the channels uncoupled; nu has mass 1/2 at 0)
Top-exponent check (full): gamma_1 -> 1/2 + (1 + sqrt(1 + 16 xi0^2))/4.

Usage: python bottom_exponent.py OUT.json [CASES]
  CASES: comma list like full:0.25,half:2 (default: full:0,0.5,1,2 and half:2)
"""
import json
import os
import sys
import time
from multiprocessing import Pool

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cartan_classes import Noise, make_class, expm_taylor, calibrate  # noqa: E402


def run(args):
    kind, xi0, N, dt, T, burn, seed = args
    os.environ["OMP_NUM_THREADS"] = "1"
    rng = np.random.default_rng(seed)
    n = 2 * N
    proj, _ = make_class("A", n)
    import cartan_classes as cc
    cc.CLASSES["A"] = (cc.CLASSES["A"][0], n)
    lp1, _, _ = calibrate("A", rng)
    noise = Noise(proj, n, 1 / np.sqrt(lp1), 0.0, rng)
    Xi = xi0 * np.eye(N)
    if kind == "half":
        Xi[N // 2:, N // 2:] = 0
    S = np.zeros((n, n), complex); S[:N, N:] = Xi; S[N:, :N] = Xi.conj().T
    half = expm_taylor(S * dt / 2, np.eye(n), 12)
    W = np.linalg.qr(rng.standard_normal((n, N)) + 1j * rng.standard_normal((n, N)))[0]
    nsteps, nburn = int(T / dt), int(burn / dt)
    logs = np.zeros(N); cnt = 0
    blocks = []; blk = np.zeros(N); bcnt = 0
    t0 = time.time()
    for t in range(nsteps):
        W = half @ expm_taylor(noise.sample(dt), half @ W)
        W, R = np.linalg.qr(W)
        if t >= nburn:
            l = np.log(np.abs(np.diag(R)))
            logs += l; cnt += 1; blk += l; bcnt += 1
            if bcnt * dt >= 50:
                blocks.append((blk / (bcnt * dt)).tolist()); blk[:] = 0; bcnt = 0
    gam = np.sort(logs / (cnt * dt))[::-1]
    B = np.array(blocks)
    err = B.std(axis=0, ddof=1) / np.sqrt(len(B)) if len(B) > 1 else np.full(N, np.nan)
    err = err[np.argsort(-(B.mean(axis=0)))] if len(B) > 1 else err
    return dict(kind=kind, xi0=xi0, N=N, dt=dt, T=T, gammas=gam.tolist(),
                gN=gam[-1], gN_err=float(err[-1]), g1=gam[0],
                pred_g1=(0.5 + (1 + np.sqrt(1 + 16 * xi0 ** 2)) / 4) if kind == "full" else None,
                seconds=time.time() - t0)


if __name__ == "__main__":
    out = sys.argv[1]
    cases = (("full", 0.0), ("full", 0.5), ("full", 1.0), ("full", 2.0), ("half", 2.0))
    if len(sys.argv) > 2:
        cases = [(c.split(":")[0], float(c.split(":")[1])) for c in sys.argv[2].split(",")]
    jobs = []
    for N in (16, 32, 64):
        T = {16: 2000.0, 32: 1500.0, 64: 1000.0}[N]
        for kind, xi0 in cases:
            jobs.append((kind, xi0, N, 0.01, T, 50.0, len(jobs) + 11))
    jobs.sort(key=lambda j: -j[2])          # big jobs first
    res = []
    with Pool(8) as pool:
        for r in pool.imap_unordered(run, jobs):
            res.append(r)
            pg = f"{r['pred_g1']:.3f}" if r["pred_g1"] else "  -  "
            print(f"{r['kind']:4s} xi0={r['xi0']:.2f} N={r['N']:3d}: g1={r['g1']:.3f} (pred {pg})  "
                  f"gN={r['gN']:.4f}+-{r['gN_err']:.4f}  N*gN={r['N']*r['gN']:.3f}  [{r['seconds']:.0f}s]", flush=True)
            json.dump(res, open(out, "w"), indent=1)
