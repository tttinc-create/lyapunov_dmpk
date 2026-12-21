"""Checks of the two exact statements of bottom_exponent.md, Appendix E (any N, any Xi).

(E.1) ln R_NN(x) = mu x + int_0^x phi dt + M_x,  mu = sigma_H^2/2N,  phi = <w_N, S w_N>,
      with M a Brownian motion of variance mu x, independent of the path of (U, f_N).
      Tested: E M = 0, Var M = mu x, Cov(M, int phi) = 0, and E R_NN^-q = e^{q(q-2) mu x/2} E exp(-q int phi).
(E.2) time reversal: (U_0, U_x, A) and (U_x, U_0, A^dagger) have the same law for stationary U.
      Tested on E Tr[A^-1 Q(U_x) A^-dagger] = E Tr[A^-dagger Q(U_0) A^-1] and on E Tr[A^dagger A Q(U_x)] = E Tr[A A^dagger Q(U_0)],
      Q(U) = Hermitian part of Xi U; the unswapped combinations are printed as controls.
Usage: OMP_NUM_THREADS=1 python exact_identities.py OUT.npy NPROC T xwin ratio xi1,xi2,...  (ratio = sigma_A^2/sigma_H^2)
"""
import os, sys, numpy as np
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import cartan_classes as cc
from cartan_classes import Noise, make_class, expm_taylor


def run(args):
    xi, T, xwin, ratio, seed, dt = args
    N = len(xi); n = 2 * N; rng = np.random.default_rng(seed)
    proj, _ = make_class("A", n); cc.CLASSES["A"] = (cc.CLASSES["A"][0], n)
    probe = Noise(proj, n, 1.0, 1.0, rng); smp = [probe.unit() for _ in range(4000)]
    vH = np.mean([np.mean(np.abs(u[0][:N, N:]) ** 2) for u in smp]); vA = np.mean([np.mean(np.abs(u[1][:N, :N]) ** 2) for u in smp])
    noise = Noise(proj, n, 1 / np.sqrt(vH * N), np.sqrt(ratio / (vA * N)), rng)      # sigma_H^2 = 1, sigma_A^2 = ratio
    mu = 1.0 / (2 * N)
    S = np.zeros((n, n), complex); S[:N, N:] = np.diag(xi); S[N:, :N] = np.diag(xi)
    half = expm_taylor(S * dt / 2, np.eye(n), 12)
    W = np.linalg.qr(rng.standard_normal((n, N)) + 1j * rng.standard_normal((n, N)))[0]
    for t in range(int(30 / dt)):
        W = np.linalg.qr(half @ expm_taylor(noise.sample(dt), half @ W))[0]
    nw = int(T / xwin); m = int(round(xwin / dt)); out = np.zeros((nw, 10))
    Xi = np.diag(xi).astype(complex)
    Q = lambda U: ((Xi @ U) + (Xi @ U).conj().T) / 2
    for k in range(nw):
        W0 = W.copy(); Rt = np.eye(N, dtype=complex); Y = 0.0; I = 0.0
        for t in range(m):
            w = W[:, -1]; ph0 = np.vdot(w, S @ w).real
            W, R = np.linalg.qr(half @ expm_taylor(noise.sample(dt), half @ W)); Rt = R @ Rt
            w = W[:, -1]; I += 0.5 * (ph0 + np.vdot(w, S @ w).real) * dt; Y += np.log(abs(R[-1, -1]))
        U0 = W0[N:] @ np.linalg.inv(W0[:N]); U1 = W[N:] @ np.linalg.inv(W[:N])
        A = W[:N] @ Rt @ np.linalg.inv(W0[:N]); Ai = np.linalg.inv(A)
        out[k] = [Y, I,
                  np.trace(Ai @ Q(U1) @ Ai.conj().T).real, np.trace(Ai.conj().T @ Q(U0) @ Ai).real,     # swapped pair
                  np.trace(Ai @ Q(U0) @ Ai.conj().T).real, np.trace(Ai.conj().T @ Q(U1) @ Ai).real,     # controls
                  np.trace(A.conj().T @ A @ Q(U1)).real, np.trace(A @ A.conj().T @ Q(U0)).real,
                  np.trace(A.conj().T @ A @ Q(U0)).real, np.trace(A @ A.conj().T @ Q(U1)).real]
    return dict(xi=xi, mu=mu, xwin=xwin, ratio=ratio, dt=dt, data=out)


def blk(a, nb=20):
    b = a[:len(a) // nb * nb].reshape(nb, -1).mean(1); return b.mean(), b.std(ddof=1) / np.sqrt(nb)


if __name__ == "__main__":
    out = sys.argv[1]; nproc = int(sys.argv[2]); T = float(sys.argv[3]); xwin = float(sys.argv[4]); ratio = float(sys.argv[5])
    xi = np.array([float(a) for a in sys.argv[6].split(",")]); dt = float(sys.argv[7]) if len(sys.argv) > 7 else 0.01
    with Pool(nproc) as p:
        res = p.map(run, [(xi, T / nproc, xwin, ratio, 900 + i, dt) for i in range(nproc)])
    d = np.concatenate([r["data"] for r in res]); mu = res[0]["mu"]
    np.save(out, dict(xi=xi, mu=mu, xwin=xwin, ratio=ratio, dt=dt, data=d), allow_pickle=True)
    Y, I = d[:, 0], d[:, 1]; M = Y - mu * xwin - I
    print("N=%d xi=%s ratio=%g x=%g dt=%g windows=%d" % (len(xi), xi, ratio, xwin, dt, len(d)))
    print("E M            = %.5f +- %.5f   (0)" % blk(M))
    print("Var M / x      = %.5f +- %.5f   (mu = %.5f)" % (*[v / xwin for v in blk((M - M.mean()) ** 2)], mu))
    print("Cov(M, I)      = %.5f +- %.5f   (0);  Var I = %.5f" % (*blk((M - M.mean()) * (I - I.mean())), I.var()))
    print("corr(M^2, I)   = %.4f, corr(M, I^2) = %.4f" % (np.corrcoef(M ** 2, I)[0, 1], np.corrcoef(M, I ** 2)[0, 1]))
    for q in (1, 2, 3):
        a = blk(np.exp(-q * Y)); b = blk(np.exp(-q * I)); f = np.exp(q * (q - 2) * mu * xwin / 2)
        print("q=%d: E R^-q = %.5f +- %.5f ;  e^{q(q-2)mu x/2} E exp(-q I) = %.5f +- %.5f" % (q, a[0], a[1], f * b[0], f * b[1]))
    names = ["Tr A^-1 Q(U_x) A^-+ | Tr A^-+ Q(U_0) A^-1", "control (unswapped U)", "Tr A+ A Q(U_x) | Tr A A+ Q(U_0)", "control (unswapped U)"]
    for j, nm in enumerate(names):
        a = blk(d[:, 2 + 2 * j]); b = blk(d[:, 3 + 2 * j]); df = blk(d[:, 2 + 2 * j] - d[:, 3 + 2 * j])
        print("%-45s %.4f +- %.4f | %.4f +- %.4f   diff %.4f +- %.4f" % (nm, a[0], a[1], b[0], b[1], df[0], df[1]))
