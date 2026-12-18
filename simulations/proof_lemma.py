"""Lemma check:  T(V,X) = xi0 * (1/(w e)) * div[ w e xi ],  xi(V) = (V G + G V)/2,
G = -(M - M^dag),  M = ((1+V)X + X(1+V))/2,  w = |det(1+V)|^{2(N-k)},  e = exp(2 N t Re Tr (1+V)X)."""
import numpy as np, io, contextlib
with contextlib.redirect_stdout(io.StringIO()):
    from proof_check import T, ru, divterm, ah
rng=np.random.default_rng(11)
G=lambda V,X: -ah(((np.eye(len(V))+V)@X+X@(np.eye(len(V))+V))/2)
worst=0
for k in (1,2,3,4,5):
    for N in (k,k+1,2*k+1,3*k+2):
        for xi0 in (0.15,0.8):
            for _ in range(4):
                V=ru(k); X=0.7*ru(k)@np.diag(rng.random(k))@ru(k)
                lhs=T(V,X,N,xi0,k); rhs=xi0*0.5*(divterm(G,'R',V,X,N,xi0,k)+divterm(G,'L',V,X,N,xi0,k))
                worst=max(worst,abs(lhs-rhs)/(1+abs(lhs)))
    print("k=%d: worst relative deviation so far %.2e"%(k,worst))
