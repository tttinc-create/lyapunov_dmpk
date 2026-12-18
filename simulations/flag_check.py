"""Check gamma_j = gamma_j^DMPK + E Re<f_j, Xi U f_j>, with f_j the QR flag inside the Lagrangian plane graph(U),
and record where f_1, f_N sit in U's spectrum (spectral measure of U at f)."""
import sys, os, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import cartan_classes as cc
from cartan_classes import Noise, make_class, expm_taylor, calibrate
from multiprocessing import Pool
def run(args):
    xi0, N, T, seed = args
    rng = np.random.default_rng(seed); n = 2*N
    proj,_ = make_class("A", n); cc.CLASSES["A"] = (cc.CLASSES["A"][0], n)
    lp1,_,_ = calibrate("A", rng); noise = Noise(proj, n, 1/np.sqrt(lp1), 0.0, rng)
    Xi = xi0*np.eye(N); S = np.zeros((n,n),complex); S[:N,N:] = Xi; S[N:,:N] = Xi
    half = expm_taylor(S*0.005, np.eye(n), 12)
    W = np.linalg.qr(rng.standard_normal((n,N))+1j*rng.standard_normal((n,N)))[0]
    dt=0.01; nb=int(50/dt); ns=int(T/dt)
    logs=np.zeros(N); cnt=0; ray=np.zeros(N); rc=0
    bins=np.linspace(-np.pi,np.pi,41); hU=np.zeros(40); h1=np.zeros(40); hN=np.zeros(40)
    for t in range(ns):
        W = half @ expm_taylor(noise.sample(dt), half @ W); W,R = np.linalg.qr(W)
        if t<nb: continue
        logs += np.log(np.abs(np.diag(R))); cnt += 1
        if t%10==0:
            W1,W2 = W[:N],W[N:]; U = W2@np.linalg.inv(W1)
            F = W1/np.linalg.norm(W1,axis=0)
            ray += np.real(np.einsum('ij,ij->j', F.conj(), Xi@U@F)); rc += 1
            ev,V = np.linalg.eig(U); th=np.angle(ev)
            hU += np.histogram(th,bins)[0]/N
            for h,f in ((h1,F[:,0]),(hN,F[:,-1])):
                p = np.abs(np.linalg.solve(V,f))**2; p/=p.sum()   # U normal up to roundoff
                h += np.histogram(th,bins,weights=p)[0]
    return dict(xi0=xi0,N=N,gam=np.sort(logs/(cnt*dt))[::-1],ray=ray/rc,hU=hU/rc,h1=h1/rc,hN=hN/rc,bins=bins)
if __name__=="__main__":
    jobs=[(x,32,400.0,i+5) for i,x in enumerate((0.0,0.25,0.75,1.0))]
    with Pool(4) as p: res=p.map(run,jobs)
    np.save(os.path.join(os.path.dirname(os.path.abspath(__file__)), "results_flag.npy"),res,allow_pickle=True)
    for r in res:
        N=r['N']; g=r['gam']; ray=r['ray']; s2=g.sum()*2/N  # sigma_H^2 estimate from Gamma_N at xi0=0 only
        print(f"xi0={r['xi0']}: gamma_1={g[0]:.3f}  Ray_1={ray[0]:.3f}  diff={g[0]-ray[0]:.3f} [DMPK 1-1/2N={1-1/(2*N):.3f}]"
              f"   gamma_N={g[-1]:.4f}  Ray_N={ray[-1]:.4f}  diff={g[-1]-ray[-1]:.4f} [DMPK 1/2N={1/(2*N):.4f}]")
