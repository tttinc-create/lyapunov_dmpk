"""Exact small-xi0 series of m = E Re<f1,U f1> for k=1, any N (D=1), from the stationary equation
L0 P + xi0 M P = 0 on the disk, P density w.r.t. Haar weight (1-|x|^2)^(N-2)."""
from fractions import Fraction as Fr
from math import factorial
import sys
def haar(a,b,N):
    if a!=b: return Fr(0)
    return Fr(factorial(a)*factorial(N-1), factorial(N-1+a))
def applyM(P,N):
    R={}
    def add(k,v):
        if v!=0: R[k]=R.get(k,0)+v
    for (a,b),c in P.items():
        add((a+1,b),(2*N-1)*c); add((a,b+1),(2*N-1)*c)
        if a>0:  # -(2 - x^2 - x xb) d_x
            add((a-1,b),-2*a*c); add((a+1,b),a*c); add((a,b+1),a*c)
        if b>0:
            add((a,b-1),-2*b*c); add((a,b+1),b*c); add((a+1,b),b*c)
    return R
def solveL0(R,N):   # find P with L0 P = R, <P>=0
    P={}
    keys=sorted(R.keys(),key=lambda k:-(k[0]+k[1]))
    maxdeg=max(a+b for a,b in R)
    for deg in range(maxdeg,-1,-1):
        for a in range(deg+1):
            b=deg-a
            lam=-Fr(a+b)-Fr(a*(a-1)+b*(b-1),N)
            rhs=R.get((a,b),Fr(0))-Fr(2*(a+1)*(b+1),N)*P.get((a+1,b+1),Fr(0))
            if (a,b)==(0,0):
                assert rhs==0, rhs
                continue
            if rhs!=0: P[(a,b)]=rhs/lam
    mean=sum(c*haar(a,b,N) for (a,b),c in P.items())
    P[(0,0)]=-mean
    return P
def series(N,order):
    P={(0,0):Fr(1)}; out=[]
    for n in range(1,order+1):
        R={k:-v for k,v in applyM(P,N).items()}
        P=solveL0(R,N)
        m=sum(c*(haar(a+1,b,N)+haar(a,b+1,N))/2 for (a,b),c in P.items())
        out.append(m)
    return out
if __name__=="__main__":
    for N in range(1,7):
        print(N, [str(c) for c in series(N,7)])
