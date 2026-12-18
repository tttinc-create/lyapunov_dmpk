import sympy as sp
N,t=sp.symbols('N t')
# ---------- k=1: P = sum (2N-1)_{a+b}/((N)_a (N)_b a! b!) (N t x)^a (N t xb)^b solves the stationary equation
x,xb=sp.symbols('x xb')
DEG=9
P=sum(sp.rf(2*N-1,a+b)/(sp.rf(N,a)*sp.rf(N,b)*sp.factorial(a)*sp.factorial(b))*(N*t*x)**a*(N*t*xb)**b
      for a in range(DEG+1) for b in range(DEG+1-a))
L0=lambda F: (2/N)*sp.diff(F,x,xb)-x*sp.diff(F,x)-xb*sp.diff(F,xb)-(x**2*sp.diff(F,x,2)+xb**2*sp.diff(F,xb,2))/N
M=lambda F: (2*N-1)*(x+xb)*F-(2-x**2-x*xb)*sp.diff(F,x)-(2-xb**2-x*xb)*sp.diff(F,xb)
res=sp.expand(L0(P)+t*M(P))
bad=[m for m,c in sp.Poly(res,x,xb,t).terms() if m[2]<=DEG and sp.simplify(c)!=0]
print("k=1: stationary equation residual terms with t-order <=",DEG,":",bad)
# ---------- k=2: Z_{N,2} = sum_kappa (Nt)^{2|kappa|} <s_kappa(H^2)> / ([N]_kappa^3 hook_kappa),  H ~ det H^{2(N-2)} e^{-TrH}
h1,h2=sp.symbols('h1 h2')
def schur2(a,b): return sp.cancel((h1**(a+1)*h2**b-h1**b*h2**(a+1))/(h1-h2))
def gp(al,kap): return sp.prod([sp.rf(al-i,ki) for i,ki in enumerate(kap)])
def hook(kap):
    kap=[k for k in kap if k>0]; conj=[sum(1 for a in kap if a>j) for j in range(kap[0])] if kap else []
    return sp.prod([(a-j-1)+(conj[j]-i-1)+1 for i,a in enumerate(kap) for j in range(a)])
def lag_avg(f,alpha):
    """<f(H)> for symmetric poly f in 2 vars: expand in Schur basis, <s_mu> = s_mu(1,1)[alpha]_mu"""
    f=sp.Poly(sp.expand(f),h1,h2); tot=0
    while not f.is_zero:
        (a,b),c=max(f.terms(),key=lambda mc: mc[0])   # leading monomial h1^a h2^b, a>=b
        tot+=c*(a-b+1)*gp(alpha,(a,b)); f=f-sp.Poly(c*schur2(a,b),h1,h2)
    return tot
def Z2(order):
    z=1
    for n in range(1,order+1):
        for b in range(0,n//2+1):
            kap=(n-b,b)
            sk=schur2(*kap).subs({h1:h1**2,h2:h2**2})
            z+=(N*t)**(2*n)*lag_avg(sk,2*N-2)/(gp(N,kap)**3*hook(kap))
    return z
Z=Z2(4)
w=[sp.factor(sp.expand(Z).coeff(t,2*j)/(4*N**2)**j) for j in range(1,5)]
fit=[2*(N-1)/N**2,(2*N-1)*(2*N**2-2*N-1)/(2*N**2*(N-1)*(N+1)**2),(2*N-1)*(4*N**3+4*N**2-8*N-9)/(6*N**2*(N-1)*(N+1)**2*(N+2)**2)]
print("k=2: formula vs exact (rational functions of N), orders 1-3:",[sp.simplify(w[j]-fit[j])==0 for j in range(3)])
ex={3:[16,sp.Rational(495,4),sp.Rational(2997,5),sp.Rational(81081,40)],4:[24,sp.Rational(20608,75),sp.Rational(444416,225),sp.Rational(1747968,175)],5:[32,sp.Rational(975,2),sp.Rational(688750,147),sp.Rational(300141875,9408)]}
for n,v in ex.items():
    print("  N=%d, orders 1-4:"%n,[sp.simplify((w[j]*(4*N**2)**(j+1)).subs(N,n)-v[j])==0 for j in range(4)])
# k=N=2 must be BGW^2 (Bessel series written out by hand)
I=lambda nu,y,K=8: sum((y/2)**(2*m+nu)/(sp.factorial(m)*sp.factorial(m+nu)) for m in range(K))
bgw=sp.expand((I(0,4*t)**2-I(1,4*t)**2)**2); Z22=sp.expand(Z.subs(N,2))
print("k=N=2: equals BGW^2 through t^8:", all(sp.simplify(Z22.coeff(t,j)-bgw.coeff(t,j))==0 for j in range(9)))
