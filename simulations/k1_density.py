import sympy as sp
from fractions import Fraction as Fr
from k1_series import applyM, solveL0
x,xb,N=sp.symbols('x xb N')
def Pn(Nv,order):
    P={(0,0):Fr(1)}; out=[]
    for n in range(order):
        P=solveL0({k:-v for k,v in applyM(P,Nv).items()},Nv); out.append(dict(P))
    return out
def fitN(pts):
    for tot in range(0,9):
        for dd in range(0,tot+1):
            dn=tot-dd
            a=sp.symbols('a0:%d'%(dn+1)); b=sp.symbols('b0:%d'%dd)
            num=sum(a[i]*N**i for i in range(dn+1)); den=N**dd+sum(b[i]*N**i for i in range(dd))
            sol=sp.solve([num.subs(N,n)-v*den.subs(N,n) for n,v in pts],list(a)+list(b),dict=True)
            if sol and dn+dd+1<len(pts)-1: return sp.factor((num/den).subs(sol[0]))
    return None
ORD=4; data={n:Pn(n,ORD) for n in range(2,14)}
for o in range(ORD):
    keys=sorted(set().union(*[set(data[n][o]) for n in data]))
    expr=0
    for (a,b) in keys:
        if a<b: continue
        f=fitN([(n,sp.Rational(data[n][o].get((a,b),Fr(0)).numerator,data[n][o].get((a,b),Fr(0)).denominator)) for n in data])
        print(f"order t^{o+1}: coeff of x^{a} xb^{b} (+c.c.):",f)
