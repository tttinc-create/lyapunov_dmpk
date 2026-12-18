import sympy as sp
from k1_series import series
t=sp.symbols('t'); ORD=11
rows={}
for n in range(1,13):
    c=series(n,ORD)
    m=sum(sp.Rational(c[i].numerator,c[i].denominator)*t**(i+1) for i in range(ORD))
    z=sp.series(sp.exp(4*n*sp.integrate(m,t)),t,0,ORD+2).removeO()
    co=[z.coeff(t,2*j) for j in range(ORD//2+2)]
    rows[n]=[co[j]/co[j-1] for j in range(1,len(co))]
    print(n,rows[n])
N=sp.symbols('N')
for j in range(len(rows[1])):
    pts=[(n,rows[n][j]) for n in rows]
    done=False
    for dn in range(1,7):
        for dd in range(0,7):
            if dn+dd+1>len(pts)-2 or done: continue
            a=sp.symbols('a0:%d'%(dn+1)); b=sp.symbols('b0:%d'%dd)
            num=sum(a[i]*N**i for i in range(dn+1)); den=N**dd+sum(b[i]*N**i for i in range(dd))
            sol=sp.solve([num.subs(N,n)-v*den.subs(N,n) for n,v in pts],list(a)+list(b),dict=True)
            if sol: print("ratio",j+1,"=",sp.factor((num/den).subs(sol[0]))); done=True
    if not done: print("ratio",j+1,"no fit")
