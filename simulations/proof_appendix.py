"""Numerical checks of the formulas in Appendix A of bottom_exponent.md (gauge-free proof).

(1) Lemma A:  T'(V,X) = xi0 * [ xi.grad ln(w e) + div xi ],  xi(V) = V G',  G' = (Xu)^dag - Xu,  u = 1+V,
    T' = -D Re Tr(hX) + (s/2)(Tr h^dag h - Re Tr(hXhX)) - xi0 Re Tr(h(2 - X^2 - X^dag X)) + xi0 (4N-2k) Re Tr X,
    h = beta u, beta = 2 xi0/s, s = D/N.
(2) Cayley form: with V = (1-i Lam)/(1+i Lam) the same field is  dLam = i(X^dag - X) - (X^dag Lam + Lam X),
    and T' * rho = xi0 * flat divergence of (rho * dLam),  rho = det(1+Lam^2)^(-N) exp(2 beta Re Tr((1+i Lam)^-1 X)).
(3) Divergence of the drift on isotropic k-planes: -(4N-2k) xi0 Re Tr X  (finite differences on U(N)xU(N)).
"""
import numpy as np
from scipy.linalg import expm
import io, contextlib
with contextlib.redirect_stdout(io.StringIO()):
    from proof_check import ru, basis, divterm
rng = np.random.default_rng(5); tr = np.trace
def Tp(V, X, N, xi0, k, D=1.0):
    s = D/N; beta = 2*xi0/s; I = np.eye(k); h = beta*(I+V); Xd = X.conj().T
    return (-D*tr(h@X) + 0.5*s*(tr(h.conj().T@h) - tr(h@X@h@X)) - xi0*tr(h@(2*I - X@X - Xd@X)) + xi0*(4*N-2*k)*tr(X)).real
Gp = lambda V, X: (X@(np.eye(len(V))+V)).conj().T - X@(np.eye(len(V))+V)
worst = 0
for k in (1, 2, 3, 4, 5):
    for N in (k, k+1, 2*k+1, 3*k+2):
        for xi0 in (0.15, 0.8):
            for _ in range(4):
                V = ru(k); X = 0.7*ru(k)@np.diag(rng.random(k))@ru(k)
                lhs = Tp(V, X, N, xi0, k); rhs = xi0*divterm(Gp, 'R', V, X, N, xi0, k)
                worst = max(worst, abs(lhs-rhs)/(1+abs(lhs)))
print("(1) lemma A, k=1..5: worst relative deviation %.1e" % worst)

def herm_basis(k):
    out = []
    for i in range(k):
        E = np.zeros((k, k), complex); E[i, i] = 1; out.append(E)
        for j in range(i+1, k):
            E = np.zeros((k, k), complex); E[i, j] = E[j, i] = 1/np.sqrt(2); out.append(E)
            E = np.zeros((k, k), complex); E[i, j] = 1j/np.sqrt(2); E[j, i] = -1j/np.sqrt(2); out.append(E)
    return out
worst = 0
for k, N, xi0 in ((1, 3, 0.4), (2, 5, 0.3), (3, 4, 0.7), (3, 8, 0.2)):
    beta = 2*xi0*N; I = np.eye(k)
    X = 0.7*ru(k)@np.diag(rng.random(k))@ru(k); Xd = X.conj().T
    A = rng.standard_normal((k, k)) + 1j*rng.standard_normal((k, k)); Lam = (A + A.conj().T)/2
    lnrho = lambda L: (-N*np.log(np.linalg.det(I + L@L)) + 2*beta*tr(np.linalg.solve(I + 1j*L, X))).real
    field = lambda L: 1j*(Xd - X) - (Xd@L + L@X)
    eps = 1e-5; val = 0
    for E in herm_basis(k):
        comp = lambda L: tr(E@field(L)).real           # component of the field along E
        val += (comp(Lam+eps*E) - comp(Lam-eps*E))/(2*eps) + comp(Lam)*(lnrho(Lam+eps*E) - lnrho(Lam-eps*E))/(2*eps)
    V = (I - 1j*Lam)@np.linalg.inv(I + 1j*Lam)
    worst = max(worst, abs(Tp(V, X, N, xi0, k) - xi0*val)/(1 + abs(xi0*val)))
print("(2) Cayley form, flat divergence in Lambda: worst relative deviation %.1e" % worst)

def ah_basis(N):
    return [1j*E for E in herm_basis(N)]
worst = 0
for N, k in ((3, 1), (4, 2), (5, 2), (4, 4)):
    Pk = np.diag([1.0]*k + [0.0]*(N-k)); Pp = np.eye(N) - Pk
    def omegas(F, C):                      # lifted drift (xi0 = 1): dF = F wF, dC = C wC
        Y = F.conj().T@C; Yd = Y.conj().T
        wF = 0.5*Pk@(Y - Yd)@Pk + Pp@Y@Pk - Pk@Yd@Pp
        wC = 0.5*Pk@(Yd - Y)@Pk + Pp@Yd@Pk - Pk@Y@Pp
        return wF, wC
    F, C = ru(N), ru(N); eps = 1e-5; div = 0
    for E in ah_basis(N):
        div += -tr(E@(omegas(F@expm(eps*E), C)[0] - omegas(F@expm(-eps*E), C)[0])).real/(2*eps)
        div += -tr(E@(omegas(F, C@expm(eps*E))[1] - omegas(F, C@expm(-eps*E))[1])).real/(2*eps)
    X = (F.conj().T@C)[:k, :k]
    worst = max(worst, abs(div + (4*N - 2*k)*tr(X).real))
print("(3) div of the drift field vs -(4N-2k) Re Tr X: worst absolute deviation %.1e" % worst)
