"""k=2 block: X = 2x2 block of F^dag U F (symmetric gauge). Build the generator on the 5 conjugation
invariants p1=TrX, q1=TrX^dag, p2=TrX^2, q2=TrX^dag^2, r=TrXX^dag, with polynomial coefficients.
Units D=1, s=1/N, xi0=t.   L = L0 + t*L1."""
import sympy as sp, itertools, pickle
k=2
Ns,t=sp.symbols('N t'); s=1/Ns
x=sp.Matrix(k,k,lambda i,j: sp.Symbol(f'x{i}{j}')); y=sp.Matrix(k,k,lambda i,j: sp.Symbol(f'y{i}{j}'))  # y_ij = conj(x_ij)
X=x; Xd=y.T
def d(a,b): return 1 if a==b else 0
# noise atoms: (name,i,j,conj)
def cov(a,b):
    """E[a*b] for atoms; nonzero only for (plain, conj) pairs"""
    (na,i,j,ca),(nb,kk,l,cb)=a,b
    if ca==cb: return 0
    if ca:  # make a plain, b conj
        return cov(b,a)
    # E[A_ij conj(B_kl)]
    if na==nb: return s*d(i,kk)*d(j,l)
    tab={('g','g2'): lambda: s*X[i,kk]*d(l,j), ('g','g3'): lambda: s*d(i,kk)*X[l,j], ('g2','g3'): lambda: s*Xd[i,kk]*X[l,j]}
    if (na,nb) in tab: return tab[(na,nb)]()
    # E[A_ij conj(B_kl)] = conj(E[B_kl conj(A_ij)])
    val=cov((nb,kk,l,False),(na,i,j,True))
    return conj(val)
def conj(e):
    e=sp.sympify(e)
    return e.xreplace({**{x[i,j]:y[i,j] for i in range(k) for j in range(k)},**{y[i,j]:x[i,j] for i in range(k) for j in range(k)}}) if e.free_symbols else e
def dX(i,j):
    c={}
    def add(atom,co): c[atom]=c.get(atom,0)+co
    add(('g2',j,i,True),1); add(('g3',j,i,True),1)
    for m in range(k):
        add(('g',i,m,False),-X[m,j]/2); add(('g',m,i,True),-X[m,j]/2)
        add(('g',m,j,False),-X[i,m]/2); add(('g',j,m,True),-X[i,m]/2)
    return c
def dXc(i,j):  # conj(dX_ij)
    return {(n,a,b,not cc):conj(co) for (n,a,b,cc),co in dX(i,j).items()}
def E(c1,c2): return sp.expand(sum(a*b*cov(u,v) for u,a in c1.items() for v,b in c2.items()))
vars_=[x[i,j] for i in range(k) for j in range(k)]+[y[i,j] for i in range(k) for j in range(k)]
dv=[dX(i,j) for i in range(k) for j in range(k)]+[dXc(i,j) for i in range(k) for j in range(k)]
C=[[E(dv[a],dv[b]) for b in range(2*k*k)] for a in range(2*k*k)]
I=sp.eye(k)
drift0=-X+s*(k*X-X.trace()*I)/2
drift1=2*I-X*X-(Xd*X+X*Xd)/2
def conjM(M): return M.applyfunc(conj)
def gen(f,dr):
    drc=conjM(dr)
    out=sum(dr[i,j]*sp.diff(f,x[i,j])+drc[i,j]*sp.diff(f,y[i,j]) for i in range(k) for j in range(k))
    return out
def gen2(f): return sp.Rational(1,2)*sum(C[a][b]*sp.diff(f,vars_[a],vars_[b]) for a in range(2*k*k) for b in range(2*k*k))
def gamma(f,h): return sum(C[a][b]*sp.diff(f,vars_[a])*sp.diff(h,vars_[b]) for a in range(2*k*k) for b in range(2*k*k))
gens={'p1':X.trace(),'q1':Xd.trace(),'p2':(X*X).trace(),'q2':(Xd*Xd).trace(),'r':(X*Xd).trace()}
names=list(gens); G=sp.symbols(names); wt={'p1':1,'q1':1,'p2':2,'q2':2,'r':2}
def monos(deg):
    res=[]
    for e in itertools.product(range(deg+1),repeat=5):
        if sum(e[i]*wt[names[i]] for i in range(5))==deg: res.append(e)
    return res
def reduce_inv(expr):
    """write invariant polynomial in x,y as polynomial in generators (coefficients may contain N)"""
    expr=sp.expand(expr)
    if expr==0: return sp.Integer(0)
    P=sp.Poly(expr,*vars_); res=0
    degs=sorted({sum(m) for m in P.monoms()})
    for dg in degs:
        part=sum(c*sp.prod([v**e for v,e in zip(vars_,m)]) for m,c in P.terms() if sum(m)==dg)
        ms=monos(dg); a=sp.symbols(f'a0:{len(ms)}')
        ans=sum(ai*sp.prod([gens[names[i]]**e[i] for i in range(5)]) for ai,e in zip(a,ms))
        eqs=sp.Poly(sp.expand(ans-part),*vars_).coeffs()
        sol=sp.solve(eqs,a,dict=True)
        assert sol, ("not invariant-reducible",dg)
        res+=sum(sol[0].get(ai,0)*sp.prod([G[i]**e[i] for i in range(5)]) for ai,e in zip(a,ms))
    return sp.expand(res)
out={'L0':{}, 'L1':{}, 'Gam':{}}
for n in names:
    out['L0'][n]=reduce_inv(gen(gens[n],drift0)+gen2(gens[n]))
    out['L1'][n]=reduce_inv(gen(gens[n],drift1))
    print(n,'L0:',out['L0'][n],'   L1:',out['L1'][n],flush=True)
for a in range(5):
    for b in range(a,5):
        out['Gam'][(names[a],names[b])]=reduce_inv(gamma(gens[names[a]],gens[names[b]]))
        print('Gam',names[a],names[b],':',out['Gam'][(names[a],names[b])],flush=True)
pickle.dump({kk:{str(a):str(v) for a,v in vv.items()} for kk,vv in out.items()},open('k2_gen.pkl','wb'))
