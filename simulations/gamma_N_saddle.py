"""Large-N gamma_N from the U(k)-integral form of Z_{N,k}  (Xi = xi0*I, D=1, t = xi0/D).

ln Z_{N,k} = N^2 F(kappa,t);  gamma_N/D = (1/4) t d/dt [dF/dkappa at kappa=1].
At kappa=1 the V-saddle is V = W U^dagger with U, W free GWW(t) unitaries, so dF/dkappa is a
set of linear statistics of V plus known GWW quantities:
 weak  (t>1/2):  t dPhi/dt = 4t - 1 - t L'(t),          L = <ln|1+e^{i phi}|>
 strong(t<1/2):  Phi = 4t^2 + 2c - 2<s> - 2 sqrt(c) - 2L + <ln(s+sqrt c)>,  s = sqrt(a^2+c),
                 a = 2t|cos(phi/2)|, <1/s> = 2.
"""
import numpy as np, sys
from scipy.optimize import brentq
from scipy.stats import unitary_group
def gww_quantiles(t, N):
    th = np.linspace(-np.pi, np.pi, 400001)
    if t <= 0.5: rho = (1 + 2*t*np.cos(th))/(2*np.pi)
    else:
        lam = 1/t; rho = (2/(np.pi*lam))*np.cos(th/2)*np.sqrt(np.clip(lam/2 - np.sin(th/2)**2, 0, None))
    cdf = np.cumsum(rho); cdf /= cdf[-1]
    return np.interp((np.arange(N)+0.5)/N, cdf, th)
def Vphases(t, N, Q):
    u = np.exp(1j*gww_quantiles(t, N))
    V = (Q*u) @ Q.conj().T * u.conj()[None, :]
    return np.angle(np.linalg.eigvals(V))
def Phi(t, N, Q):
    ph = Vphases(t, N, Q); a = 2*t*np.abs(np.cos(ph/2)); L = np.mean(np.log(2*np.abs(np.cos(ph/2))))
    if t > 0.5: return ('weak', L, np.mean(1/a))
    c = brentq(lambda c: np.mean(1/np.sqrt(a*a+c)) - 2, 1e-12, 10); s = np.sqrt(a*a+c)
    return ('strong', 4*t*t + 2*c - 2*np.mean(s) - 2*np.sqrt(c) - 2*L + np.mean(np.log(s+np.sqrt(c))), c)
N = int(sys.argv[1]) if len(sys.argv) > 1 else 1500
Q = unitary_group.rvs(N, random_state=1)
h = 0.02; TS = [float(x) for x in sys.argv[2].split(",")] if len(sys.argv)>2 else (0.2,0.3,0.4,0.6,0.75,1.0,1.5,2.0)
print(f"N_matrix={N}")
for t in TS:
    p, m = Phi(t*(1+h), N, Q), Phi(t*(1-h), N, Q)
    if p[0] == 'weak':
        tLp = (p[1]-m[1])/(2*h); g = (4*t - 1 - tLp)/4
        print(f"t={t:5.2f} weak   gamma_N/D = {g:.4f}   sqrt(t(t-1/2)) = {np.sqrt(t*(t-.5)):.4f}   <1/a>={Phi(t,N,Q)[2]:.3f}")
    else:
        g = (p[1]-m[1])/(2*h)/4
        print(f"t={t:5.2f} strong gamma_N/D = {g:.4f}   expected 0        c={Phi(t,N,Q)[2]:.4f}")

# identity used in the analytic derivation (weak phase):  L = 2*Lambda - ln 2,
# Lambda = <ln|1+e^{i theta}|>_GWW = 2t(1-m) - 1/2 + ln(1+m),  m = sqrt(1-1/(2t))
print("\ncheck  L = 2*Lambda - ln2  (weak phase)")
for t in (0.6, 0.75, 1.0, 2.0):
    m = np.sqrt(1 - 1/(2*t)); Lam = 2*t*(1-m) - 0.5 + np.log(1+m)
    print(f"t={t:5.2f}  L(matrix) = {Phi(t,N,Q)[1]:.5f}   2*Lambda - ln2 = {2*Lam-np.log(2):.5f}")
