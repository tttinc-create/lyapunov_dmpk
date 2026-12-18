"""Metropolis sampling of the BGW Gibbs law pi(U) ~ exp((2N/D) Re Tr Xi U) on U(N), Xi diagonal.

Moves: independent U(2) rotations on a random pairing of rows (left-invariant, symmetric proposal).
Checks the exact Lagrangian-plane result of bottom_exponent.md against Brezin-Gross at large N:
  full Xi = I     -> E Re Tr XiU / N = 0.75   (GWW weak phase)
  half Xi = 2 P   -> 0.8214                   (Brezin-Gross strong phase, c = 0.081)
Chains start from U = I and from Haar to bracket equilibration.
"""
import numpy as np, sys
def mc(xi, D=1.0, sweeps=20000, burn=2000, eps=0.5, seed=0, start='I'):
    rng=np.random.default_rng(seed); N=len(xi); beta=2*N/D
    U=np.eye(N,dtype=complex) if start=='I' else np.linalg.qr(rng.standard_normal((N,N))+1j*rng.standard_normal((N,N)))[0]; out=[]; acc=0
    for s in range(sweeps):
        perm=rng.permutation(N); p=perm[:N//2]; q=perm[N//2:2*(N//2)]
        h=rng.standard_normal((len(p),4))*eps
        # G = expm(i*(h0 I + h1 sx + h2 sy + h3 sz))
        th=np.sqrt(h[:,1]**2+h[:,2]**2+h[:,3]**2)+1e-300; ph=np.exp(1j*h[:,0])
        c=np.cos(th); sn=1j*np.sin(th)/th
        G00=ph*(c+sn*h[:,3]); G11=ph*(c-sn*h[:,3]); G01=ph*sn*(h[:,1]-1j*h[:,2]); G10=ph*sn*(h[:,1]+1j*h[:,2])
        old=xi[p]*U[p,p].real+xi[q]*U[q,q].real
        new=xi[p]*(G00*U[p,p]+G01*U[q,p]).real+xi[q]*(G10*U[p,q]+G11*U[q,q]).real
        ok=np.log(rng.random(len(p)))<beta*(new-old); acc+=ok.mean()
        P,Q=p[ok],q[ok]; Up,Uq=U[P].copy(),U[Q].copy()
        U[P]=G00[ok,None]*Up+G01[ok,None]*Uq; U[Q]=G10[ok,None]*Up+G11[ok,None]*Uq
        if s%50==0:
            U,_=np.linalg.qr(U); U=U*np.sign(np.diag(_).real)[None,:]  # re-unitarize (QR phase fix keeps U close)
        if s>=burn: out.append((xi*np.diag(U).real).sum()/N)
    o=np.array(out); b=o[:len(o)//20*20].reshape(20,-1).mean(1)
    return o.mean(), b.std()/np.sqrt(20), acc/sweeps
if __name__ == "__main__":
    for N in (16, 32, 64):
        full = np.full(N, 1.0); half = np.r_[np.full(N // 2, 2.0), np.zeros(N // 2)]
        for name, xi in (("full xi0=1", full), ("half xi0=2", half)):
            eps = 1.2 / np.sqrt(2 * N * xi.max())
            r = [mc(xi, eps=eps, sweeps=30000, burn=10000, start=st, seed=i) for i, st in enumerate("IH")]
            print(f"N={N:3d} {name}: from I {r[0][0]:.4f}+-{r[0][1]:.4f}, from Haar {r[1][0]:.4f}+-{r[1][1]:.4f}  acc {r[0][2]:.2f}", flush=True)
