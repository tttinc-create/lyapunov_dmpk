import sys, os, numpy as np
import os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import cartan_classes as cc
from cartan_classes import Noise, make_class, expm_taylor, calibrate
from multiprocessing import Pool
from scipy.optimize import brentq
def run(args):
    xa,xb,N,T,seed=args
    rng=np.random.default_rng(seed); n=2*N
    proj,_=make_class("A",n); cc.CLASSES["A"]=(cc.CLASSES["A"][0],n)
    lp1,_,_=calibrate("A",rng); noise=Noise(proj,n,1/np.sqrt(lp1),0.0,rng)
    xi=np.r_[np.full(N//2,xa),np.full(N-N//2,xb)]
    S=np.zeros((n,n),complex); S[:N,N:]=np.diag(xi); S[N:,:N]=np.diag(xi)
    half=expm_taylor(S*0.005,np.eye(n),12)
    W=np.linalg.qr(rng.standard_normal((n,N))+1j*rng.standard_normal((n,N)))[0]
    dt=0.01; acc=np.zeros((2,4)); c=0; logs=np.zeros(N); lc=0
    for t in range(int(T/dt)):
        W=half@expm_taylor(noise.sample(dt),half@W); W,R=np.linalg.qr(W)
        if t*dt<50: continue
        logs+=np.log(np.abs(np.diag(R))); lc+=1
        if t%5==0:
            for k,col in enumerate((0,N-1)):
                w=W[:,col]; p=np.abs(w[:N]+w[N:])**2/2; m=np.abs(w[:N]-w[N:])**2/2
                acc[k]+= [p[:N//2].sum(), m[:N//2].sum(), p[N//2:].sum(), m[N//2:].sum()]
            c+=1
    return (xa,xb,N,acc/c,np.sort(logs/(lc*dt))[::-1])
if __name__=="__main__":
    jobs=[(1.0,3.0,32,500.0,1),(0.4,3.0,32,500.0,2),(0.75,1.5,32,500.0,3),(1.0,3.0,64,300.0,4)]
    with Pool(4) as p: res=p.map(run,jobs)
    for xa,xb,N,a,g in res:
        D=1+1.0/N   # effective noise strength of these runs (seen at Xi=0)
        f=lambda q: 0.5*xa/(xa*xa-q*q)+0.5*xb/(xb*xb-q*q)-2/D
        gb=brentq(f,0,xa*(1-1e-12)) if f(0)<0 else 0.0
        at=brentq(lambda z: 0.25*(1/(z-xa)+1/(z+xa)+1/(z-xb)+1/(z+xb))-2/D, xb*(1+1e-9), 50)
        s=np.array([xa,-xa,xb,-xb])
        pb=(D/2)*0.25/(np.abs(s)-gb*np.sign(s)); pt=(D/2)*0.25/(at-s)
        print(f"xi=({xa},{xb}) N={N}  modes s = +xa, -xa, +xb, -xb")
        print("   bottom vector weights: measured",np.round(a[1],4)," predicted",np.round(pb,4), f"  gamma_N: sim {g[-1]:.4f} pred {gb:.4f}")
        print("   top vector weights:    measured",np.round(a[0],4)," predicted",np.round(pt,4))
