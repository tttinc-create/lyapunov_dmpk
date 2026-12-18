"""Direct test of stationarity for k=2: is  int_{U(2)} dV |det(1+V)|^{2(N-2)} T(V,X) exp(beta Re Tr (1+V)X) = 0 ?"""
import numpy as np
from proof_check import T, ru
rng=np.random.default_rng(3)
def grid(nth=24,nang=40):
    u,wu=np.polynomial.legendre.leggauss(nth); u=(u+1)/2; wu=wu/2
    ang=np.arange(nang)*2*np.pi/nang
    Vs=[];W=[]
    for ui,wi in zip(u,wu):
        c,s=np.sqrt(1-ui),np.sqrt(ui)
        for al in ang:
            for ga in ang:
                S=np.array([[c*np.exp(1j*al),-s*np.exp(-1j*ga)],[s*np.exp(1j*ga),c*np.exp(-1j*al)]])
                for ph in ang[:nang//2]:      # phase e^{i ph}, ph in [0,pi) suffices (center Z2)
                    Vs.append(np.exp(1j*ph)*S); W.append(wi)
    return Vs,np.array(W)/np.sum(W)
Vs,W=grid()
for N,xi0 in ((4,0.2),(5,0.3),(3,0.25)):
    k=2; beta=2*xi0*N; X=0.7*ru(2)@np.diag(rng.random(2))@ru(2)
    w=np.array([abs(np.linalg.det(np.eye(2)+V))**(2*(N-k)) for V in Vs])
    e=np.array([np.exp(beta*np.trace((np.eye(2)+V)@X).real) for V in Vs])
    Tv=np.array([T(V,X,N,xi0,k) for V in Vs])
    print(f"N={N} xi0={xi0}:  int w e = {np.sum(W*w*e):.6e}   int w T e = {np.sum(W*w*Tv*e):.3e}   int w |T| e = {np.sum(W*w*abs(Tv)*e):.3e}")
