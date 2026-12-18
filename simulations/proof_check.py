"""Test: with h = beta(1+V), beta = 2 xi0/s, is  T(V,X) * w * e  a total derivative on U(k)?
T = Ltilde e_h / e_h for plane wave e_h = exp(Re Tr hX) (formula derived by Ito calculus, symmetric gauge),
w = |det(1+V)|^{2(N-k)}.  Candidate vector fields V -> V exp(eps*G) or exp(eps*G) V with G anti-Hermitian."""
import numpy as np, itertools
rng=np.random.default_rng(1)
def ru(k):
    q,r=np.linalg.qr(rng.standard_normal((k,k))+1j*rng.standard_normal((k,k))); return q*(np.diag(r)/abs(np.diag(r)))
tr=lambda A: np.trace(A)
def T(V,X,N,xi0,k):
    s=1.0/N; D=1.0; beta=2*xi0/s; I=np.eye(k); h=beta*(I+V); Xd=X.conj().T; hd=h.conj().T
    Q=X@h+h@X
    EZ2=(2*s*tr(hd@h)+0.5*s*tr(Q.conj().T@Q)+s*tr(hd@Xd@h@X).real-s*tr(hd@Xd@X@h)-s*tr(hd@X@h@Xd).real-s*tr(hd@h@X@Xd)).real
    L0=(-D*tr(h@X)+0.5*s*(k*tr(h@X)-tr(X)*tr(h))-s/8*tr(Q@Q)).real+0.25*EZ2
    B=2*I-X@X-0.5*(Xd@X+X@Xd)
    return L0-xi0*tr(h@B).real+xi0*(4*N-2*k)*tr(X).real
def basis(k):
    out=[]
    for i in range(k):
        E=np.zeros((k,k),complex); E[i,i]=1j; out.append(E)
    for i in range(k):
        for j in range(i+1,k):
            E=np.zeros((k,k),complex); E[i,j]=1; E[j,i]=-1; out.append(E/np.sqrt(2))
            E=np.zeros((k,k),complex); E[i,j]=1j; E[j,i]=1j; out.append(E/np.sqrt(2))
    return out
from scipy.linalg import expm
def divterm(Gf,side,V,X,N,xi0,k):
    """[xi(w e) + w e div xi]/(w e) for field xi(V) = V G(V) (side R) or G(V) V (side L)"""
    beta=2*xi0*N; I=np.eye(k); G=Gf(V,X)
    dV = V@G if side=='R' else G@V
    val=beta*tr(dV@X).real+2*(N-k)*tr(np.linalg.solve(I+V,dV)).real
    eps=1e-5; div=0
    for E in basis(k):
        if side=='R':
            Gp=Gf(V@expm(eps*E),X); Gm=Gf(V@expm(-eps*E),X)
        else:
            Gp=Gf(expm(eps*E)@V,X); Gm=Gf(expm(-eps*E)@V,X)
        div+=(-tr(E@(Gp-Gm)/(2*eps))).real      # <E, dG> with <A,B> = -Tr(AB)
    return val+div
ah=lambda M: M-M.conj().T
cands={'(1+V)X':lambda V,X: -ah((np.eye(len(V))+V)@X), 'X(1+V)':lambda V,X: -ah(X@(np.eye(len(V))+V)),
       'sym':lambda V,X: -0.5*ah((np.eye(len(V))+V)@X+X@(np.eye(len(V))+V)),
       'VX':lambda V,X:-ah(V@X),'XV':lambda V,X:-ah(X@V), 'X+VX':lambda V,X:-ah(X+V@X)}
for k,N in ((1,3),(2,5),(3,7)):
    xi0=0.37
    print("k=%d N=%d"%(k,N))
    for name,Gf in cands.items():
        for side in 'RL':
            r=[]
            for _ in range(3):
                V=ru(k); X=0.6*ru(k)@np.diag(rng.random(k))@ru(k)
                r.append(T(V,X,N,xi0,k)/divterm(Gf,side,V,X,N,xi0,k))
            print(f"   G=-ah[{name}], side {side}: T/div =",np.round(r,5))
