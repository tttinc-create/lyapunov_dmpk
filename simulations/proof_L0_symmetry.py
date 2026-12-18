"""(i) Is L0 symmetric w.r.t. Haar on conjugation-invariant polynomials (k=2)?  E[f L0 g] = E[g L0 f]."""
import sys; import os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import itertools, sympy as sp
from fractions import Fraction as Fr
import k2_series as K
def haar_moments(N,maxdeg):
    A0,A1=K.build(N); M={(0,0,0,0,0):Fr(1)}
    for d in range(1,maxdeg+1):
        ms=K.monos(d); idx={e:i for i,e in enumerate(ms)}
        A=sp.zeros(len(ms),len(ms)); rhs=sp.zeros(len(ms),1)
        for i,e in enumerate(ms):
            for c,v in A0(e).items():
                if K.deg(c)==d: A[i,idx[c]]+=sp.Rational(v.numerator,v.denominator)
                else: rhs[i]-=sp.Rational(v.numerator,v.denominator)*sp.Rational(M[c].numerator,M[c].denominator)
        sol=A.LUsolve(rhs)
        for e,i in idx.items(): M[e]=Fr(int(sp.numer(sol[i])),int(sp.denom(sol[i])))
    return M,A0
for N in (4,5,7):
    M,A0=haar_moments(N,6)
    mons=[e for d in range(1,4) for e in K.monos(d)]
    bad=0
    for f in mons:
        for g in mons:
            lhs=sum(v*M[tuple(a+b for a,b in zip(f,c))] for c,v in A0(g).items())
            rhs=sum(v*M[tuple(a+b for a,b in zip(g,c))] for c,v in A0(f).items())
            bad+= lhs!=rhs
    print(f"N={N}: {len(mons)**2} pairs of invariant monomials (degree<=3), asymmetric pairs: {bad}")
