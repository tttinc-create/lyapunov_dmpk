"""Lyapunov transition across symmetry classes: generic simulator.

For a matrix group G (closed under dagger) acting on V = C^n we simulate
    dT = (S dt + o dX) T,   dX = dX_p + dX_k,
with K-invariant Gaussian noise obtained by projecting a complex Ginibre matrix
onto the Lie algebra g (fixed space of commuting isometric involutions) and
splitting it into Hermitian (p) and anti-Hermitian (k) parts.  The top k
exponents are computed with QR re-orthonormalisation (Benettin), applying
exp(S dt/2) exp(dX) exp(S dt/2) per step (Stratonovich / Wong-Zakai).

The drift S in p is "zero bulk + one spike xi" (Kramers-doubled where the class
forces it).  The large-N prediction (closure_lemma.md) is
    gamma_1 = lam_p - D/2 + max(D/2, xi),
    overlap of the plane with the xi-eigenspace = (#selected directions) * max(0, 1 - D/(2 xi)),
where lam_p (stretching rate) and D (mixing rate) are measured directly from
the noise at the final plane, so no normalisation conventions enter.

Usage:  python cartan_classes.py OUT.json [quick]
"""
import json
import os
import sys
import time
from multiprocessing import Pool

import numpy as np

# ---------------------------------------------------------------- structures

def sigma_flux(n):
    h = n // 2
    return np.diag(np.r_[np.ones(h), -np.ones(h)])


def swap(n):
    h = n // 2
    s = np.zeros((n, n)); s[:h, h:] = np.eye(h); s[h:, :h] = np.eye(h)
    return s


def Jmat(m):
    """Real symplectic unit on C^m (m even): pairs (2i, 2i+1); J^2 = -1."""
    return np.kron(np.eye(m // 2), np.array([[0.0, 1.0], [-1.0, 0.0]]))


def make_class(name, n):
    """Return (list of involutions on gl(n,C), drift builder, k-plane note)."""
    inv = []
    Sg = sigma_flux(n)
    if name in ("A", "AI", "AII", "D", "C"):           # transfer-matrix (flux) classes
        inv.append(lambda X: -Sg @ X.conj().T @ Sg)    # X^+ Sigma + Sigma X = 0
    if name == "AI":                                   # T* = sx T sx
        sx = swap(n)
        inv.append(lambda X: sx @ X.conj() @ sx)
    if name == "AII":                                  # T* = K T K^-1, K = [[0,J],[J,0]]
        h = n // 2
        K = np.zeros((n, n)); K[:h, h:] = Jmat(h); K[h:, :h] = Jmat(h)
        Ki = np.linalg.inv(K)
        inv.append(lambda X: Ki @ X.conj() @ K)
    if name in ("D", "BDI"):                           # real
        inv.append(lambda X: X.conj())
    if name in ("C", "CII"):                           # quaternionic: X = J^-1 Xbar J
        J = Jmat(n); Ji = np.linalg.inv(J)
        inv.append(lambda X: Ji @ X.conj() @ J)
    if name == "DIII":                                 # so(n, C): X = -X^T
        inv.append(lambda X: -X.T)
    if name == "CI":                                   # sp(n, C): X = J X^T J
        J = Jmat(n)
        inv.append(lambda X: J @ X.T @ J)
    # AIII: gl(n, C), no constraint

    def proj(Z):
        X = Z
        for f in inv:
            X = 0.5 * (X + f(X))
        return X

    def drift(xi):
        S = np.zeros((n, n), complex)
        h = n // 2
        if name in ("A", "AI", "D"):
            S[0, h] = S[h, 0] = xi
        elif name in ("AII", "C"):                     # Kramers-doubled spike
            S[0, h] = S[h, 0] = S[1, h + 1] = S[h + 1, 1] = xi
        elif name in ("AIII", "BDI"):
            S[0, 0] = xi
        elif name == "CII":
            S[0, 0] = S[1, 1] = xi
        elif name == "DIII":
            S[0, 1], S[1, 0] = 1j * xi, -1j * xi
        elif name == "CI":
            S[0, 0], S[1, 1] = xi, -xi
        return S

    return proj, drift


CLASSES = {  # name: (description, n)
    "A":    ("U(N,N), unitary DMPK",                 200),
    "AI":   ("U(N,N) with T*=sx T sx, orthogonal DMPK", 200),
    "AII":  ("U(2N,2N) with Kramers TRS, symplectic DMPK", 200),
    "D":    ("SO(N,N), real flux-preserving",        200),
    "C":    ("Sp(N,N), quaternionic flux-preserving", 200),
    "AIII": ("GL(N,C), MBM beta=2",                  200),
    "BDI":  ("GL(N,R), MBM beta=1",                  200),
    "CII":  ("U*(2N) = GL(N,H), MBM beta=4",         200),
    "DIII": ("SO(n,C)",                              200),
    "CI":   ("Sp(n,C)",                              200),
}

# ---------------------------------------------------------------- dynamics

def expm_taylor(X, V, order=8):
    out = V.copy(); term = V
    for j in range(1, order + 1):
        term = X @ term / j
        out = out + term
    return out


class Noise:
    def __init__(self, proj, n, sp, sk, rng):
        self.proj, self.n, self.sp, self.sk, self.rng = proj, n, sp, sk, rng

    def unit(self):
        Z = (self.rng.standard_normal((self.n, self.n)) + 1j * self.rng.standard_normal((self.n, self.n))) / np.sqrt(2 * self.n)
        X = self.proj(Z)
        return 0.5 * (X + X.conj().T), 0.5 * (X - X.conj().T)

    def sample(self, dt):
        Xp, Xk = self.unit()
        return np.sqrt(dt) * (self.sp * Xp + self.sk * Xk)


def rates(noise, W, nsamp=300):
    """lam_p = E Tr(P Xp Q Xp)/k, D = Tr W^+ E[X^+ Q X] W / k (per unit time)."""
    k = W.shape[1]
    P = W @ W.conj().T; Q = np.eye(noise.n) - P
    lp = Dm = 0.0
    for _ in range(nsamp):
        Xp, Xk = noise.unit()
        Xp, Xk = noise.sp * Xp, noise.sk * Xk
        X = Xp + Xk
        lp += np.real(np.trace(P @ Xp @ Q @ Xp))
        Dm += np.real(np.trace(W.conj().T @ X.conj().T @ Q @ X @ W))
    return lp / nsamp / k, Dm / nsamp / k


def run(args):
    name, sp, sk, xi, k, dt, T, burn, seed = args
    os.environ["OMP_NUM_THREADS"] = "1"
    rng = np.random.default_rng(seed)
    n = CLASSES[name][1]
    proj, drift = make_class(name, n)
    S = drift(xi)
    assert np.allclose(proj(S), S) and np.allclose(S, S.conj().T), name
    ev, U = np.linalg.eigh(S)
    E = U[:, ev > xi / 2] if xi > 0 else np.zeros((n, 0))
    noise = Noise(proj, n, sp, sk, rng)
    half = expm_taylor(S * dt / 2, np.eye(n), 12)
    W = np.linalg.qr(rng.standard_normal((n, k)) + 1j * rng.standard_normal((n, k)))[0]
    nsteps, nburn = int(T / dt), int(burn / dt)
    logs = np.zeros(k); ov = 0.0; cnt = 0
    t0 = time.time()
    for t in range(nsteps):
        W = half @ expm_taylor(noise.sample(dt), half @ W)
        W, R = np.linalg.qr(W)
        if t >= nburn:
            logs += np.log(np.abs(np.diag(R)))
            ov += np.real(np.trace(E.conj().T @ W @ W.conj().T @ E))
            cnt += 1
    gam = logs / (cnt * dt)
    lp, D = rates(noise, W)
    nsel = 2 if name in ("AII", "C", "CII") else 1          # Kramers-doubled spike
    pred_g1 = lp - D / 2 + max(D / 2, xi)
    pred_ov = min(nsel, k) * max(0.0, 1 - D / (2 * xi)) if xi > 0 else 0.0
    return dict(name=name, sp=sp, sk=sk, xi=xi, k=k, dt=dt, T=T, n=n,
                gammas=gam.tolist(), overlap=ov / cnt, lam_p=lp, D=D,
                pred_gamma1=pred_g1, pred_overlap=pred_ov,
                pred_gamma2=(pred_g1 if nsel == 2 else lp),
                seconds=time.time() - t0)


def calibrate(name, rng):
    """Unit-scale lam_p and D contributions at a random plane (k=2)."""
    n = CLASSES[name][1]
    proj, _ = make_class(name, n)
    W = np.linalg.qr(rng.standard_normal((n, 2)) + 1j * rng.standard_normal((n, 2)))[0]
    lp1, Dp = rates(Noise(proj, n, 1.0, 0.0, rng), W, 100)
    _, Dk = rates(Noise(proj, n, 0.0, 1.0, rng), W, 100)
    return lp1, Dp, Dk


if __name__ == "__main__":
    out = sys.argv[1]
    quick = len(sys.argv) > 2 and sys.argv[2] == "quick"
    rng = np.random.default_rng(0)
    xi, k = 1.5, 2
    dt, T, burn = (0.01, 20.0, 5.0) if quick else (0.005, 200.0, 40.0)
    jobs = []
    names = ["A", "AI"] if quick else list(CLASSES)
    for name in names:
        lp1, Dp, Dk = calibrate(name, rng)
        sp = 1 / np.sqrt(lp1)                        # lam_p = 1
        for Dt in ((2.0,) if quick else (1.0, 2.0, 4.0)):
            Dk_needed = Dt - Dp * sp ** 2            # D = sp^2 Dp + sk^2 Dk
            if Dk_needed < -1e-9:
                continue
            sk = np.sqrt(max(Dk_needed, 0.0) / Dk)
            jobs.append((name, sp, sk, xi, k, dt, T, burn, len(jobs) + 1))
        print(name, "calib: lam_p/sp^2 =", round(lp1, 4), " D_p/sp^2 =", round(Dp, 4), " D_k/sk^2 =", round(Dk, 4), flush=True)
    with Pool(min(8, len(jobs))) as pool:
        res = []
        for r in pool.imap_unordered(run, jobs):
            res.append(r)
            print(f"{r['name']:5s} D={r['D']:.3f} lam_p={r['lam_p']:.3f}  g1={r['gammas'][0]:.3f} (pred {r['pred_gamma1']:.3f})  "
                  f"g2={r['gammas'][1]:.3f} (pred {r['pred_gamma2']:.3f})  ov={r['overlap']:.3f} (pred {r['pred_overlap']:.3f})  [{r['seconds']:.0f}s]", flush=True)
            json.dump(res, open(out, "w"), indent=1)
