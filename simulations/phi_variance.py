"""Fluctuations of phi = <w_N, S w_N> (bottom_exponent.md, Appendix E): the quantity that controls the
difference between the quenched exponent gamma_N and the decay rate of the second moment.

Records, for each case, the time series of block means (block length tb) of phi and of d ln R_NN / dt, and
the single-time variance of phi.  Then  sigma_phi^2 = tb * Var(block mean of phi)  (asymptotic variance), and
tb * Var(block mean of the exponent) should equal  sigma_H^2/2N + sigma_phi^2.
Noise normalised exactly: sigma_H^2 = D = 1, sigma_A = 0.
Usage: OMP_NUM_THREADS=1 python phi_variance.py OUT.npy NPROC tb  N:xi:T,...   (xi = number, or a+b for two levels)
"""
import os, sys, time, numpy as np
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import cartan_classes as cc
from cartan_classes import Noise, make_class, expm_taylor


def run(args):
    N, xs, T, tb, seed = args
    t0 = time.time(); rng = np.random.default_rng(seed); n = 2 * N
    proj, _ = make_class("A", n); cc.CLASSES["A"] = (cc.CLASSES["A"][0], n)
    probe = Noise(proj, n, 1.0, 0.0, rng)
    v = np.mean([np.mean(np.abs(probe.unit()[0][:N, N:]) ** 2) for _ in range(max(50, 6400 // N))])
    noise = Noise(proj, n, 1 / np.sqrt(v * N), 0.0, rng)
    xi = np.r_[np.full(N // 2, float(xs.split("+")[0])), np.full(N - N // 2, float(xs.split("+")[1]))] if "+" in xs else np.full(N, float(xs))
    S = np.zeros((n, n), complex); S[:N, N:] = np.diag(xi); S[N:, :N] = np.diag(xi)
    dt = 0.01; half = expm_taylor(S * dt / 2, np.eye(n), 12)
    W = np.linalg.qr(rng.standard_normal((n, N)) + 1j * rng.standard_normal((n, N)))[0]
    for t in range(int(50 / dt)):
        W = np.linalg.qr(half @ expm_taylor(noise.sample(dt), half @ W))[0]
    m = int(round(tb / dt)); nb = int(T / tb); ph = np.zeros(nb); ex = np.zeros(nb); s1 = s2 = 0.0
    for b in range(nb):
        for t in range(m):
            w = W[:, -1]; p = np.vdot(w, S @ w).real; ph[b] += p; s1 += p; s2 += p * p
            W, R = np.linalg.qr(half @ expm_taylor(noise.sample(dt), half @ W)); ex[b] += np.log(abs(R[-1, -1]))
    ph /= m; ex /= m * dt; c = nb * m
    return dict(N=N, xi=xs, T=T, tb=tb, ph=ph, ex=ex, var1=s2 / c - (s1 / c) ** 2, sec=time.time() - t0)


def avar(b, tb, k=1):
    """tb*k * variance of means over k consecutive blocks, with a jackknife-free chi^2 error"""
    c = b[:len(b) // k * k].reshape(-1, k).mean(1); return tb * k * c.var(ddof=1), tb * k * c.var(ddof=1) * np.sqrt(2 / (len(c) - 1))


if __name__ == "__main__":
    out = sys.argv[1]; nproc = int(sys.argv[2]); tb = float(sys.argv[3])
    cases = [(int(a.split(":")[0]), a.split(":")[1], float(a.split(":")[2]), tb, 700 + i) for i, a in enumerate(sys.argv[4].split(","))]
    with Pool(nproc) as p:
        res = p.map(run, cases, chunksize=1)
    np.save(out, res, allow_pickle=True)
    for r in res:
        N = r["N"]; mu = 1 / (2 * N); a1 = avar(r["ph"], tb); a4 = avar(r["ph"], tb, 4); e1 = avar(r["ex"], tb)
        print("N=%3d xi=%-6s gamma_N=%.4f  E phi + mu=%.4f  Var_pi(phi)=%.5f  sigma_phi^2=%.5f +- %.5f (4 blocks: %.5f +- %.5f)  "
              "N sigma_phi^2=%.3f  var rate of exponent=%.5f +- %.5f vs mu+sigma_phi^2=%.5f  (%.0f s)" % (
                  N, r["xi"], r["ex"].mean(), r["ph"].mean() + mu, r["var1"], a1[0], a1[1], a4[0], a4[1], N * a1[0], e1[0], e1[1], mu + a1[0], r["sec"]))
