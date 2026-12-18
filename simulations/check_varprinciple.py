# Run: python check_varprinciple.py   (numpy, scipy)
# Check: (i) argmax of free fitness F(m) = <s>_m + (D/2) int log(dm/dnu) dnu over m = (bulk density r) + atom w at xi
#            reproduces h = max(a_*, xi), w = max(0, 1 - (D/2) G(xi));
#        (ii) sup F = (D/2) J(nu, 2/D, xi) (Guionnet-Husson), J = th*xi + (v-xi)G(v) - log th - int log|v-x| dnu - 1.
import numpy as np
from scipy.optimize import minimize_scalar, brentq
from scipy.integrate import quad

def case(nu_pdf, lo, hi, D, xi):
    G = lambda z: quad(lambda x: nu_pdf(x)/(z-x), lo, hi)[0]
    # optimal bulk for fixed multiplier lam: r = (D/2)/(lam - s); mass (D/2)G(lam) = 1 - w
    def F_of_w(w):
        if (D/2)*G(hi+1e-12) > 1-w:
            lam = brentq(lambda z: (D/2)*G(z) - (1-w), hi+1e-12, 1e4); wb = 0.0
        else:   # bulk saturated: remaining mass condenses at the edge
            lam = hi; wb = 1 - w - (D/2)*G(hi+1e-12)
        r = lambda x: (D/2)/(lam-x)
        return w*xi + wb*hi + quad(lambda x: x*r(x)*nu_pdf(x), lo, hi)[0] + (D/2)*quad(lambda x: np.log(r(x))*nu_pdf(x), lo, hi)[0]
    res = minimize_scalar(lambda w: -F_of_w(w), bounds=(0, 1-1e-9), method='bounded', options={'xatol':1e-10})
    w_opt, Fmax = res.x, -res.fun
    if F_of_w(0.0) >= Fmax: w_opt, Fmax = 0.0, F_of_w(0.0)
    # GH
    th = 2/D
    v = xi if G(xi) <= th else brentq(lambda z: G(z)-th, hi+1e-9, 1e4)
    J = th*xi + (v-xi)*G(v) - np.log(th) - quad(lambda x: np.log(abs(v-x))*nu_pdf(x), lo, hi)[0] - 1
    w_pred = max(0.0, 1-(D/2)*G(xi))
    print(f"D={D} xi={xi}: w_opt={w_opt:.4f} (pred {w_pred:.4f})   supF={Fmax:.5f}  (D/2)J={D/2*J:.5f}")

semi = lambda x: 2/np.pi*np.sqrt(max(1-x*x, 0))   # semicircle on [-1,1]
unif = lambda x: 0.5                               # uniform on [-1,1]
for D in (0.5, 1.0, 2.0):
    case(semi, -1, 1, D, 1.5)
for D in (1.0, 2.0, 4.0):
    case(unif, -1, 1, D, 2.0)
