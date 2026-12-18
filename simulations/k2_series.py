"""Exact series in t=xi0/D of E Tr X (k=2 block), any N, from moment recursion on 5 invariants."""
import sympy as sp, pickle, itertools, sys
from fractions import Fraction as Fr
names=['p1','q1','p2','q2','r']; wt=[1,1,2,2,2]
G=sp.symbols(names); Ns=sp.Symbol('N')
raw=pickle.load(open(__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'k2_gen.pkl'),'rb'))
def topoly(expr,N):
    P=sp.Poly(sp.sympify(expr,locals={n:g for n,g in zip(names,G)}|{'N':Ns}).subs(Ns,N),*G)
    return {m:Fr(int(sp.numer(c)),int(sp.denom(c))) for m,c in P.terms() if c!=0}
def pmul(A,B):
    R={}
    for a,ca in A.items():
        for b,cb in B.items():
            k=tuple(i+j for i,j in zip(a,b)); R[k]=R.get(k,0)+ca*cb
    return R
def padd(R,A,c=1):
    for k,v in A.items():
        R[k]=R.get(k,0)+c*v
def deg(e): return sum(a*b for a,b in zip(e,wt))
def monos(d):
    return [e for e in itertools.product(*[range(d//w+1) for w in wt]) if deg(e)==d]
def build(N):
    L0={n:topoly(raw['L0'][n],N) for n in names}; L1={n:topoly(raw['L1'][n],N) for n in names}
    Gam={}
    for a in range(5):
        for b in range(a,5):
            Gam[(a,b)]=Gam[(b,a)]=topoly(raw['Gam'][str((names[a],names[b]))],N)
    def act(e,first,second):
        R={}
        for i in range(5):
            if e[i]==0: continue
            ei=list(e); ei[i]-=1
            if first: padd(R,pmul({tuple(ei):Fr(e[i])},first[names[i]]))
            if second:
                for j in range(5):
                    if ei[j]==0: continue
                    eij=list(ei); eij[j]-=1
                    padd(R,pmul({tuple(eij):Fr(e[i]*ei[j])},Gam[(i,j)]),Fr(1,2))
        return {k:v for k,v in R.items() if v!=0}
    return (lambda e: act(e,L0,True)), (lambda e: act(e,L1,False))
def series(N,ORD):
    A0,A1=build(N)
    M=[{(0,0,0,0,0):Fr(1)}]+[{(0,0,0,0,0):Fr(0)} for _ in range(ORD)]
    for n in range(ORD+1):
        for d in range(1,ORD-n+2):
            ms=monos(d); idx={e:i for i,e in enumerate(ms)}
            A=sp.zeros(len(ms),len(ms)); rhs=sp.zeros(len(ms),1)
            for i,e in enumerate(ms):
                for c,v in A0(e).items():
                    if deg(c)==d: A[i,idx[c]]+=sp.Rational(v.numerator,v.denominator)
                    else: rhs[i]-=sp.Rational(v.numerator,v.denominator)*sp.Rational(M[n][c].numerator,M[n][c].denominator)
                if n>0:
                    for c,v in A1(e).items():
                        mm=M[n-1][c]; rhs[i]-=sp.Rational(v.numerator,v.denominator)*sp.Rational(mm.numerator,mm.denominator)
            sol=A.LUsolve(rhs)
            for e,i in idx.items(): M[n][e]=Fr(int(sp.numer(sol[i])),int(sp.denom(sol[i])))
    return [M[n][(1,0,0,0,0)] for n in range(ORD+1)]
if __name__=="__main__":
    ORD=int(sys.argv[1]) if len(sys.argv)>1 else 5
    for N in [int(a) for a in sys.argv[2:]] or [3,4,5]:
        print(N,[str(c) for c in series(N,ORD)],flush=True)
