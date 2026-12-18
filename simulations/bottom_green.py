"""Test of the Green's-function reading of the bottom vector (bottom_exponent.md, SCBA/ladder section).

Two independent trajectories give two Lagrangian planes L1, L2 (orthonormal bases W1, W2).
For the two-sided problem at a point t:  D_-(t) = L (past),  D_+(t) = Sigma L' (future, independent).
The row vector of G(x', t), x' -> -inf, is  Sigma a  with  a = Pi_L^dagger w_N,
Pi_L = projector on L along D_+.  The ladder predicts for the squared-norm-weighted weights of a
on the S-eigenmodes the same values as for w_N:  N p_i^+- = (D/4)/(r_i -+ g).
Records: weights of w_N; weights of a (weighted by |a|^2, and per-sample normalised); E|a|^2;
and Q11 = block of Pi_R - Pi_L, whose trace is the SCBA self-energy (i * sum cot(theta/2)).
Usage: OMP_NUM_THREADS=1 python bottom_green.py OUT.npy [N] [T] [kind:lo:hi,...]
"""
import os, sys, numpy as np
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import cartan_classes as cc
from cartan_classes import Noise, make_class, expm_taylor, calibrate
from bottom_bulk import quantiles


def wts(v, N):
    return np.array([np.abs(v[:N] + v[N:]) ** 2 / 2, np.abs(v[:N] - v[N:]) ** 2 / 2])


def run(args):
    law, N, T, seed = args
    rng = np.random.default_rng(seed); n = 2 * N
    proj, _ = make_class("A", n); cc.CLASSES["A"] = (cc.CLASSES["A"][0], n)
    lp1, _, _ = calibrate("A", rng); noise = Noise(proj, n, 1 / np.sqrt(lp1), 0.0, rng)
    xi = quantiles(law, N) if law[0] != "two" else np.r_[np.full(N // 2, law[1]), np.full(N // 2, law[2])]
    S = np.zeros((n, n), complex); S[:N, N:] = np.diag(xi); S[N:, :N] = np.diag(xi)
    sig = np.r_[np.ones(N), -np.ones(N)]
    dt = 0.01; half = expm_taylor(S * dt / 2, np.eye(n), 12)
    Ws = [np.linalg.qr(rng.standard_normal((n, N)) + 1j * rng.standard_normal((n, N)))[0] for _ in range(2)]
    pw = np.zeros((2, N)); pa = np.zeros((2, N)); pan = np.zeros((2, N)); na = []; c = 0; logs = np.zeros(N); lc = 0
    for t in range(int(T / dt)):
        for k in range(2):
            Wk = half @ expm_taylor(noise.sample(dt), half @ Ws[k]); Ws[k], R = np.linalg.qr(Wk)
            if t * dt >= 50: logs += np.log(np.abs(np.diag(R))); lc += 1
        if t * dt < 50 or t % 20: continue
        for k in range(2):
            W = Ws[k]; V = sig[:, None] * Ws[1 - k]          # L and D_+
            Bm = np.concatenate([W, V], axis=1)
            PiL = W @ np.linalg.inv(Bm)[:N, :]
            w = W[:, N - 1]; a = PiL.conj().T @ w
            pw += wts(w, N); pa += wts(a, N); n2 = np.vdot(a, a).real; pan += wts(a, N) / n2; na.append(n2); c += 1
    return dict(law=law, N=N, xi=xi, gammas=np.sort(logs / (lc * dt))[::-1], pw=pw / c, pa=pa / c, pan=pan / c, na=np.array(na))


if __name__ == "__main__":
    out = sys.argv[1]; N = int(sys.argv[2]); T = float(sys.argv[3])
    laws = [(a.split(":")[0], float(a.split(":")[1]), float(a.split(":")[2])) for a in sys.argv[4].split(",")]
    with Pool(len(laws)) as p:
        res = p.map(run, [(l, N, T, 11 + i) for i, l in enumerate(laws)])
    np.save(out, res, allow_pickle=True)
