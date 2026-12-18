import sys, numpy as np
import os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import cartan_classes as cc
from cartan_classes import Noise, make_class, expm_taylor, calibrate
from multiprocessing import Pool
def run(args):
    xo,xbulk,N,T,seed=args
    rng=np.random.default_rng(seed); n=2*N
    proj,_=make_class("A",n); cc.CLASSES["A"]=(cc.CLASSES["A"][0],n)
    lp1,_,_=calibrate("A",rng); noise=Noise(proj,n,1/np.sqrt(lp1),0.0,rng)
    xi=np.full(N,xbulk); xi[0]=xo
    S=np.zeros((n,n),complex); S[:N,N:]=np.diag(xi); S[N:,:N]=np.diag(xi)
    half=expm_taylor(S*0.005,np.eye(n),12)
    W=np.linalg.qr(rng.standard_normal((n,N))+1j*rng.standard_normal((n,N)))[0]
    dt=0.01; ov=0; c=0; logs=np.zeros(N); lc=0
    for t in range(int(T/dt)):
        W=half@expm_taylor(noise.sample(dt),half@W); W,R=np.linalg.qr(W)
        if t*dt<50: continue
        logs+=np.log(np.abs(np.diag(R))); lc+=1
        if t%5==0:
            w=W[:,N-1]; ov+=abs(w[0]+w[N])**2/2; c+=1
    g=np.sort(logs/(lc*dt))[::-1]
    return xo,xbulk,N,g[-1],g[-2],ov/c
if __name__=="__main__":
    jobs=[(xo,2.0,N,400.0,i) for i,(xo,N) in enumerate([(0.5,32),(1.0,32),(1.4,32),(1.9,32),(0.5,64),(1.0,64),(1.4,64),(1.9,64)])]
    with Pool(8) as p: res=p.map(run,jobs)
    D=1.0; gs=np.sqrt(2.0*(2.0-D/2))
    print(f"bulk xi=2, D=1: bulk value g* = {gs:.4f}.  Prediction: gamma_N = min(g*, xi_o); overlap = 1-(D/2)*xi/(xi^2-xi_o^2) if xi_o<g*, else 0")
    for xo,xb,N,gN,gN1,ov in res:
        po=max(0,1-(D/2)*xb/(xb*xb-xo*xo)) if xo<gs else 0.0
        print(f"  xi_o={xo} N={N}: gamma_N={gN:.4f} (pred {min(gs,xo):.4f})  gamma_(N-1)={gN1:.4f} (pred {gs:.4f})  overlap with outlier + mode={ov:.3f} (pred {po:.3f})")
