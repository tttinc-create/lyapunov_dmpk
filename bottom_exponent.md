# The bottom exponent $\gamma_N$ in coherent DMPK

*Companion to `dmpk_lyapunov_phase_transition.md`. Unitary class A, notation as there:*

$$dT=(S\,dt+\circ d\mathcal H+\circ d\mathcal A)\,T\ \text{ on } U(N,N),\qquad S=\begin{pmatrix}0&\Xi\\ \Xi^\dagger&0\end{pmatrix},\qquad D=\sigma_H^2+\sigma_A^2,\qquad \sigma_H^2=1/\ell .$$

The smallest positive exponent $\gamma_N$ controls transport: $\langle\ln g\rangle\approx-2\gamma_NL$ at long distance, so
$\xi_{\mathrm{loc}}=1/\gamma_N$. The top-exponent theory of the main note follows a $k$-plane with $k$ fixed as
$N\to\infty$ and says nothing at $k=N$.

**Plan.** §1 sets up the exact reduction. §2–3 give the stationary law of the $k\times k$ block for
$\Xi=\xi_0I$ and, from it, every exponent at every $N$. §4 takes $N\to\infty$ and obtains
$\gamma_N\to\sqrt{\xi_0(\xi_0-D/2)}$, then the whole spectrum and the crossover (§4.1–4.2). §5–6 treat general $\Xi$. Appendix A is the proof of §2, Appendix B collects all
numerical checks, Appendix C is an independent large-$N$ closure, Appendix D has the details of §5–6, Appendix E
examines the assumptions of §6.

Math is written with `$…$` and `$$…$$` (renders in the VS Code preview, GitHub and pandoc).

## 0. Summary

| statement | status |
|---|---|
| The reflection matrix $U$ of the semi-infinite guide has stationary law $\pi(U)\propto\exp\big(\tfrac{2N}{D}\operatorname{Re}\operatorname{Tr}\Xi U\big)$, at every $N$; $\Gamma_N=\sigma_H^2N/2+\langle\operatorname{Re}\operatorname{Tr}\Xi U\rangle_\pi$ (§1.2). | exact |
| $\gamma_j=\sigma_H^2\tfrac{2N-2j+1}{2N}+\mathbb E\operatorname{Re}\langle f_j,\Xi Uf_j\rangle$ (§1.3). | exact |
| $\Xi=\xi_0I$: the $k\times k$ block has stationary density $P_k(X)=\int_{U(k)}dV\,\lvert\det(1+V)\rvert^{2(N-k)}e^{2Nt\operatorname{Re}\operatorname{Tr}[(1+V)X]}$, $t=\xi_0/D$ (§2). | proved (Appendix A) |
| Hence $\Gamma_k=\sigma_H^2k(1-\tfrac{k}{2N})+\tfrac{D}{4N}\,t\partial_t\ln\mathcal Z_{N,k}$, with $\mathcal Z_{N,1}={}_1F_2(N-\tfrac12;N,N;4N^2t^2)$ and $\mathcal Z_{N,N}=Z_{\mathrm{BGW}}^2$ (§3). | exact |
| $\Xi=\xi_0I$: $\gamma_N\to\sqrt{\xi_0(\xi_0-D/2)}$ for $\xi_0>D/2$, and $0$ below (§4). | saddle point of the exact formula, in closed form in both phases (§4, §4.1). Simulations agree to $\approx1\%$ (Appendix B) |
| $\Xi=\xi_0I$: every exponent at large $N$, $\gamma(\kappa)$ of (4.1)–(4.2). Strong phase: $N\gamma_N\to\sigma_H^2/2+Dt^2/(1-4t^2)$ (§4.1). | closed-form saddle of the exact formula (Appendix D.6); 19 simulated spectra agree with rms deviation $\le0.004$ (B.10); the coefficient equals (5.3) |
| Crossover: $\gamma_N\simeq DN^{-1/3}f\big(N^{2/3}(t-\tfrac12)\big)$, with the mean-field estimate (4.3) of $f$ (§4.2). | scaling form from matching the two phases; exact $f$ not derived; simulations are 8–12% below the estimate at $x=0$ (B.10) |
| General $\Xi$, weak phase: $\gamma_N\to g$ with $\int d\nu_+\,\xi/(\xi^2-g^2)=2/D$; weights $(D/2)\nu(ds)/\lvert s-g\rvert$; bottom-edge transition $\gamma_N=\min(g_\ast,\xi_o)$ (§5). | derived at large $N$ from the two-sided Green's function (SCBA + ladder, §6), not proved; confirmed numerically on two-level, one-weak-channel and continuous $\Xi$ (B.7) |
| The Brezin–Gross constant is the band-centre self-energy of the wire, $\eta=D\sqrt c$ (§6.2). | SCBA reproduces the Brezin–Gross condition exactly |
| Strong phase: weights $(D/2)\nu(ds)/\sqrt{s^2+cD^2}$ and $N\gamma_N\to1/(2\ell_{\mathrm{eff}})$, eq. (5.3). | from the ladder, the Einstein relation and DMPK universality (§6.4); agrees with simulations within errors of 3–5% (B.9); for $\Xi=\xi_0I$ identical to the saddle result of §4.1 |
| Energy dependence: SCBA (6.5), in-gap exponent (6.6), gap edge $E_g$ where $\gamma_N(E)\to0$ (§6.6). | same derivation as §6; the in-gap value agrees with simulations after $1/N$ extrapolation at one energy; near the gap edge the test is not sharp (B.11) |
| $\ln R_{NN}(x)=\tfrac{\sigma_H^2}{2N}x+\int_0^x\langle w_N,Sw_N\rangle dt+M_x$ with $M$ a Brownian motion independent of $(U,w_N)$; hence $\gamma_N\ge\sigma_H^2/2N+{}$(decay rate of the averaged intensity) (E.1–E.2). | proved, every $N$ and $\Xi$; checked numerically (E.5) |
| Time reversal: $(U(0),U(x),A)\overset d=(U(x),U(0),A^\dagger)$; the ladder weights are those of $w_N$ in the intensity-weighted average (E.3). | proved up to a standard convergence step; checked numerically (E.5) |
| A proof of §6: exactness of non-crossing diagrams (power counting only, D.7); that the local mass $\langle w_N,Sw_N\rangle$ self-averages, (E.4), which is what remains of assumptions 2 and 3; assumption 4. The exact crossover function $f$. | open; the variance in (E.4) is $O(1/N)$ numerically |

## 1. Setup: the reflection matrix and the flag

### 1.1 Lagrangian plane

The span of the $N$ growing directions of $T$ is a maximal isotropic (Lagrangian) plane for
$\Sigma=\operatorname{diag}(I,-I)$. Every such plane is a graph $\{(a,Ua)\}$ with $U\in U(N)$, and $T$ acts by the Möbius map

$$U\ \mapsto\ (T_{21}+T_{22}U)\,A^{-1},\qquad A=T_{11}+T_{12}U\in GL(N,\mathbb C).$$

$U$ is the reflection matrix of the semi-infinite sample in the flux basis. $A$ carries the growth
inside the plane: the positive exponents $\gamma_1\ge\dots\ge\gamma_N$ of $T$ are the exponents of $A$. Inserting
$dT_{12}=\Xi\,dt+dB$, $dT_{21}=\Xi^\dagger dt+dB^\dagger$, $dT_{11}=d\alpha$, $dT_{22}=d\beta$ (Stratonovich):

$$dU=(\Xi^\dagger-U\Xi U)\,dt+U\big[(U^\dagger dB^\dagger-dB\,U)+(U^\dagger d\beta\,U-d\alpha)\big],\qquad dA=\big[\tfrac12\sigma_H^2+\Xi U\big]A\,dt+(dB\,U+d\alpha)A .$$

The noise of $U$ is Brownian motion on $U(N)$ with rate $2D/N$ ($dB\,U$ is Ginibre and independent of
$U$). The drift is a gradient: $\Xi^\dagger-U\Xi U=2\nabla\operatorname{Re}\operatorname{Tr}\Xi U$ for the bi-invariant metric.

### 1.2 Gibbs law and the sum rule

A gradient flow with isotropic noise has a Gibbs stationary law:

$$\boxed{\ \pi(U)\ \propto\ \exp\Big(\frac{2N}{D}\operatorname{Re}\operatorname{Tr}\Xi U\Big)\,dU\ }\qquad\text{(exact, finite }N).$$

This is the Brezin–Gross–Witten (BGW) model with external field $\Xi/D$. Taking the trace of the drift
of $A$ gives the sum of all positive exponents,

$$\Gamma_N=\sum_j\gamma_j=\sigma_H^2\frac N2+\langle\operatorname{Re}\operatorname{Tr}\Xi U\rangle_\pi .$$

**Large $N$ (Brezin–Gross).** With $a_i=\xi_i/D$ and $s_i=\sqrt{a_i^2+c}$,

$$F=\frac2N\sum_i s_i-\frac1{2N^2}\sum_{i,j}\ln(s_i+s_j)-c-\frac34,\qquad\frac1N\langle\operatorname{Re}\operatorname{Tr}\Xi U\rangle=\frac D2\,\frac{dF}{d\tau}\Big|_{\tau=1}\ \ (a\to\tau a),$$

$$c=0\ \text{ if }\ \frac1N\sum_i\frac1{a_i}\le2\ \ \text{(weak phase)},\qquad\text{otherwise }\ \frac1N\sum_i\frac1{s_i}=2\ \ \text{(strong phase)}.$$

In terms of the singular-value law $\nu$ of $\Xi$ the weak phase is $\int d\nu(\xi)/\lvert\xi\rvert\le2/D$. For $\Xi=\xi_0I$ this is
the Gross–Witten–Wadia (GWW) model with coupling $\lambda=D/\xi_0$, transition at $\xi_0=D/2$, and
$\langle\operatorname{Re}\operatorname{Tr}\Xi U\rangle/N=\xi_0^2/D$ for $\xi_0\le D/2$, $\ \xi_0-D/4$ for $\xi_0\ge D/2$. In the weak phase the eigenphases of
$U$ have a gap around $-1$; in the strong phase they cover the circle.

### 1.3 The flag formula

Let $f_1,\dots,f_N$ be the Oseledets/QR flag of $A$ inside the Lagrangian plane. The noise $dB\,U+d\alpha$ is
isotropic given the past, so its Itô terms do not depend on the flag and give the DMPK ladder:

$$\gamma_j=\sigma_H^2\,\frac{2N-2j+1}{2N}+\mathbb E\operatorname{Re}\langle f_j,\Xi Uf_j\rangle,\qquad\gamma_N=\frac{\sigma_H^2}{2N}+\mathbb E\operatorname{Re}\langle y,\Xi Uy\rangle\quad(y=f_N).$$

Summing over $j$ gives back $\Gamma_N$. So $\Gamma_N$ needs only $\pi(U)$, but an individual exponent needs the joint
law of $U$ and the flag.

**Tangent cocycle.** For $U'=(T_{21}+T_{22}U)A^{-1}$ one has $T_{22}-U'T_{12}=U'A^{-\dagger}U^\dagger$, so a tangent vector
$X=U^\dagger\delta U$ evolves as $X'=A^{-\dagger}XA^{-1}$. (Perturb $U'A=T_{21}+T_{22}U$ and use $T_{11}^\dagger T_{12}=T_{21}^\dagger T_{22}$,
$T_{22}^\dagger T_{22}-T_{12}^\dagger T_{12}=I$.) Hence the flow of $U$ has Lyapunov spectrum $\{-(\gamma_i+\gamma_j)\}$: $2\gamma_N$ is the
slowest relaxation rate of $U$, the rate at which two reflection matrices driven by the same disorder
synchronise.

### 1.4 The block ($\Xi=\xi_0I$)

From here to §4, $\Xi=\xi_0I$ (or $\xi_0$ times a unitary). Let $F_k=(f_1,\dots,f_k)$ and

$$X=F_k^\dagger UF_k\quad(k\times k,\ \text{defined up to conjugation by }U(k)).$$

By the flag formula the partial sums are

$$\Gamma_k=\sum_{j\le k}\gamma_j=\sigma_H^2k\Big(1-\frac k{2N}\Big)+\xi_0\,\langle\operatorname{Re}\operatorname{Tr}X\rangle .\tag{1.1}$$

$X$ is a closed diffusion: it is a function of the isotropic $k$-plane spanned by the columns of
$\binom{F_k}{UF_k}$, on which $T$ acts linearly (Appendix A.1). For $k=N$ it is $U$ itself. For $k=1$ it is a
diffusion in the unit disk,

$$dx=\big[\xi_0(2-x^2-\lvert x\rvert^2)-Dx\big]dt+d\eta,\qquad\mathbb E\lvert d\eta\rvert^2=\frac{2D}N\,dt,\qquad\mathbb E\,d\eta^2=-\frac{2D}N\,x^2\,dt .$$

For $k<N$ the stationary law is not of Gibbs form in $X$: the drift is a gradient only for a metric in
which the $k^2$ directions inside the block weigh twice the others, while the noise is isotropic.

## 2. The stationary law of the block

Notation: $t=\xi_0/D$, $s=D/N$, $\beta=2Nt$. $\mu_k(dX)$ is the law of $X$ at $\xi_0=0$, the $k\times k$ corner of a Haar
unitary.

**Theorem.** The stationary law of $X$ is $P_k(X)\,\mu_k(dX)/\mathcal Z_{N,k}$ with

$$\boxed{\ P_k(X)=\int_{U(k)}dV\ \lvert\det(1+V)\rvert^{2(N-k)}\ \exp\Big(2Nt\operatorname{Re}\operatorname{Tr}\big[(1+V)X\big]\Big)\ }\tag{2.1}$$

where $dV$ is Haar measure.

* $k=N$: the weight is 1 and $\int dV\,e^{2Nt\operatorname{Re}\operatorname{Tr}VX}=Z_{\mathrm{BGW}}$ for unitary $X$, so $P_N\propto e^{2Nt\operatorname{Re}\operatorname{Tr}U}$: the
  Gibbs law of §1.2.
* $k=1$: a mixture of plane waves $e^{\operatorname{Re}(hx)}$ over the circle $h=2Nt(1+e^{i\theta})$ with weight $\lvert1+e^{i\theta}\rvert^{2N-2}$.

**Proof (Appendix A), in four steps.**

1. The process lives on the manifold of isotropic $k$-planes, a homogeneous space of
   $K=U(N)\times U(N)$. At $\xi_0=0$ its generator $L_0$ is $\tfrac{D}{2N}$ times the $K$-Laplacian (a Casimir argument).
   So $L_0$ is symmetric for the invariant measure and depends only on $D$.
2. The drift is a vector field $V_S$ with divergence $-(4N-2k)\,\xi_0\operatorname{Re}\operatorname{Tr}X$. A density $\varrho$ is stationary
   iff $L_0\varrho-V_S\varrho+(4N-2k)\,\xi_0\operatorname{Re}\operatorname{Tr}X\,\varrho=0$.
3. On a plane wave $e_h=e^{\operatorname{Re}\operatorname{Tr}hX}$ this operator acts by multiplication by

$$T_h=-D\operatorname{Re}\operatorname{Tr}(hX)+\frac s2\Big(\operatorname{Tr}h^\dagger h-\operatorname{Re}\operatorname{Tr}(hXhX)\Big)-\xi_0\operatorname{Re}\operatorname{Tr}\big(h(2-X^2-X^\dagger X)\big)+(4N-2k)\,\xi_0\operatorname{Re}\operatorname{Tr}X .$$

4. For $h=\beta u$, $u=1+V$, the product of $T_h$ with the integrand of (2.1) is a total divergence on
   $U(k)$, of the vector field $V\mapsto V\,[(Xu)^\dagger-Xu]$. Its integral over $U(k)$ vanishes.

## 3. All exponents at finite $N$

Integrating (2.1) against $\mu_k$, and using that $X$ is the $k\times k$ corner of $U$:

$$\mathcal Z_{N,k}(t)=\int_{U(k)}dV\,\lvert\det(1+V)\rvert^{2(N-k)}\,Z_N^{\mathrm{BGW}}\big[t(1+V)\oplus0_{N-k}\big],\qquad Z_N^{\mathrm{BGW}}[A]=\int_{U(N)}dU\,e^{N\operatorname{Tr}(AU+U^\dagger A^\dagger)} .\tag{3.1}$$

$Z_N^{\mathrm{BGW}}[A]$ depends only on the singular values of $A$. With $e^{i\varphi_j}$ the eigenvalues of $V$ these are
$a_j=2t\lvert\cos(\varphi_j/2)\rvert$, plus $N-k$ zeros, so

$$\mathcal Z_{N,k}\propto\int\prod_{j=1}^kd\varphi_j\ \prod_{i<j}\big\lvert e^{i\varphi_i}-e^{i\varphi_j}\big\rvert^2\ \prod_j\big(2\cos\tfrac{\varphi_j}2\big)^{2(N-k)}\ Z_N^{\mathrm{BGW}}(a_1,\dots,a_k,0,\dots,0).\tag{3.2}$$

**Exponents.** $h=\beta(1+V)$ is normal and $\int\mu_k(dX)\,X\,e_h(X)=h^\dagger\Phi(hh^\dagger)$ with $\Phi$ Hermitian, so
$\langle\operatorname{Re}\operatorname{Tr}VX\rangle=\langle\operatorname{Re}\operatorname{Tr}X\rangle$ in the joint measure of $(V,X)$. Hence $t\partial_t\ln\mathcal Z_{N,k}=4Nt\,\langle\operatorname{Re}\operatorname{Tr}X\rangle$, and with (1.1)

$$\boxed{\ \Gamma_k=\sigma_H^2k\Big(1-\frac k{2N}\Big)+\frac D{4N}\,t\,\partial_t\ln\mathcal Z_{N,k}(t),\qquad\gamma_k=\Gamma_k-\Gamma_{k-1}\ }\tag{3.3}$$

* $k=1$: $Z_N^{\mathrm{BGW}}$ with a rank-one source is ${}_0F_1(;N;N^2a^2)$, and $\cos^2(\varphi/2)$ is Beta$(N-\tfrac12,\tfrac12)$ distributed
  under the weight $(2\cos\tfrac\varphi2)^{2N-2}d\varphi$. So $\mathcal Z_{N,1}={}_1F_2(N-\tfrac12;N,N;4N^2t^2)$ and

$$\gamma_1=\sigma_H^2\Big(1-\frac1{2N}\Big)+\frac D{4N}\,t\,\partial_t\ln{}_1F_2\big(N-\tfrac12;\,N,N;\,4N^2t^2\big).$$

  At $N=1$ this is the Bessel ratio $I_1(2t)/I_0(2t)$; as $N\to\infty$ it tends to the main-note value
  $\sqrt{1+1/16t^2}-1/4t$.
* $k=N$: $\mathcal Z_{N,N}=\int dU\,dV\,e^{2Nt\operatorname{Re}\operatorname{Tr}(U+VU)}=Z_{\mathrm{BGW}}(t)^2$, with $Z_{\mathrm{BGW}}=\det[I_{i-j}(2Nt)]$.
* Bottom exponent at finite $N$:

$$\gamma_N=\frac{\sigma_H^2}{2N}+\frac D{4N}\,t\,\partial_t\ln\frac{Z_{\mathrm{BGW}}(t)^2}{\mathcal Z_{N,N-1}(t)} .\tag{3.4}$$

## 4. $\gamma_N$ at large $N$ from the stationary law

This derivation uses (3.2)–(3.4), the Brezin–Gross large-$N$ formula, and free probability. It does not
use any self-averaging assumption. Take $D=1$ (so $t=\xi_0$); $\gamma_N$ scales with $D$.

**Saddle point.** Let $k=\kappa N$ and let $\rho$ be the density of the eigenphases $\varphi$ of $V$. Then
$\ln\mathcal Z_{N,k}=N^2F(\kappa,t)+O(N)$, $F=\max_\rho\mathcal S$, where, with $s(\varphi)=\sqrt{a(\varphi)^2+c}$ and $a=2t\lvert\cos\tfrac\varphi2\rvert$,

$$\mathcal S=\kappa^2\!\iint\!\rho\rho'\ln\lvert e^{i\varphi}-e^{i\varphi'}\rvert+2\kappa(1-\kappa)\!\int\!\rho\ln\lvert1+e^{i\varphi}\rvert+2\Big[\kappa\!\int\!\rho s+(1-\kappa)\sqrt c\Big]-\frac12\Big[\kappa^2\!\iint\!\rho\rho'\ln(s+s')+2\kappa(1-\kappa)\!\int\!\rho\ln(s+\sqrt c)+(1-\kappa)^2\ln2\sqrt c\Big]-c-\frac34 .$$

The first two terms are the Vandermonde and the weight in (3.2); the rest is Brezin–Gross for the
sources $(a_j)$ plus $N-k$ zeros. $\mathcal S$ is stationary in $c$. By (3.3),

$$\gamma(\kappa)=\sigma_H^2(1-\kappa)+\frac D4\,t\,\partial_t\,\partial_\kappa F(\kappa,t),\qquad\gamma_N\to\frac D4\,t\,\partial_t\Phi(t),\qquad\Phi:=\partial_\kappa F\big|_{\kappa=1}.$$

By the envelope theorem $\Phi=\partial_\kappa\mathcal S$ at fixed $\rho=\rho^\ast$, the saddle at $\kappa=1$.

**The saddle at $\kappa=1$.** There $\mathcal Z_{N,N}=\int dU\,dW\,e^{2Nt\operatorname{Re}\operatorname{Tr}(U+W)}$ with $W=VU$. So $V=WU^\dagger$, where $U$, $W$ are
independent GWW unitaries, asymptotically free: $\rho^\ast=\rho_t\boxtimes\rho_t$.

**Weak phase ($t>\tfrac12$, $c=0$ at $\kappa=1$).** Differentiating $\mathcal S$ in $\kappa$ at $\kappa=1$ and comparing with $\mathcal S$ itself,

$$\Phi=2F(1,t)-2t\!\int\!\rho^\ast\lvert1+e^{i\varphi}\rvert-L(t)+\ln t+{\mathrm{const}},\qquad L(t):=\int\rho^\ast\ln\lvert1+e^{i\varphi}\rvert=\frac1N\big\langle\ln\lvert\det(U+W)\rvert\big\rangle .$$

Known pieces: $F(1,t)=2F_{\mathrm{GWW}}$ with $t\partial_tF_{\mathrm{GWW}}=2t-\tfrac12$, and (envelope in $t$)
$t\partial_tF(1,t)=2t\int\rho^\ast\lvert1+e^{i\varphi}\rvert-\tfrac12$, so $2t\int\rho^\ast\lvert1+e^{i\varphi}\rvert=4t-\tfrac12$. Therefore

$$t\,\partial_t\Phi=4t-1-t\,L'(t).$$

**The log-determinant.** For a free product of two symmetric laws on the circle, the S-transform gives
$L=\operatorname{Re}\big[2\ell_t(\zeta_\ast)+\ln(1+\psi_\ast)\big]$, where $\ell_t(\zeta)=\int\rho_t\ln(1-\zeta e^{i\theta})$, $\psi_t$ is the moment generating function
of $\rho_t$, $\psi_\ast=\psi_t(\zeta_\ast)$, and $\zeta_\ast^2(1+\psi_\ast)/\psi_\ast=-1$. For any symmetric $\rho_t$ with a gap at $\theta=\pi$ the solution is
$\zeta_\ast=-1$, $\psi_\ast=-\tfrac12$. Hence

$$L=2\Lambda-\ln2,\qquad\Lambda(t)=\int\rho_t(\theta)\ln\lvert1+e^{i\theta}\rvert\,d\theta .$$

In the variable $u=\sin(\theta/2)$ the gapped GWW density is a semicircle of radius $1/\sqrt{2t}$, and the
semicircle log-potential gives, with $m_c=\sqrt{1-1/2t}$,

$$\Lambda=2t(1-m_c)-\tfrac12+\ln(1+m_c),\qquad t\,\Lambda'=2t-\tfrac12-2t\,m_c .$$

**Result.** $t\,\partial_t\Phi=4t-1-2t\Lambda'=4t\,m_c$, so

$$\boxed{\ \gamma_N\ \to\ D\,t\,m_c=\sqrt{\xi_0\big(\xi_0-\tfrac D2\big)}\qquad(\xi_0>D/2)\ }$$

Here $m_c=\cos(\theta_c/2)$, with $\pm\theta_c$ the edges of the GWW arc. Numerical checks: Appendix B.2, B.6.

**Strong phase ($t<\tfrac12$).** At $\kappa=1$ the Brezin–Gross constant is $c>0$ and $\rho^\ast$ is ungapped. The free-probability
route is not needed: the closed-form saddle of §4.1 gives $\gamma(\kappa)\to0$ as $\kappa\to1$, with the coefficient of
$1/N$. This agrees with the numerical saddle (Appendix B.6) and the closure of Appendix C.

**What this derivation assumes.** (i) The stationary law (2.1) at $k=N-1$, proved in Appendix A. (ii) The
Brezin–Gross formula with a macroscopic source and one zero eigenvalue, and the Coulomb-gas saddle
point. (iii) Asymptotic freeness of $U$ and $W$, which is standard. (iv) That $O(N)$ corrections to
$\ln\mathcal Z_{N,k}$ depend smoothly on $\kappa$, so that they contribute $O(1/N)$ to $\gamma_N$.

**Not done.** The exact scaling function of the crossover at $\xi_0=D/2$ (§4.2), which needs the $O(N)$ term
of $\ln(Z_{\mathrm{BGW}}^2/\mathcal Z_{N,N-1})$ in the double-scaling window.

### 4.1 The whole spectrum: the saddle for every $\kappa$

The saddle of $\mathcal S$ can be solved in closed form for every $\kappa\in(0,1]$ and both phases (Appendix D.6). In
the variable $u=(s-\sqrt c)/Y\in[0,1]$, $Y=\sqrt{4t^2+c}-\sqrt c$, the two logarithmic kernels of $\mathcal S$ combine and
the saddle is a one-cut log-gas on $[\omega^2,1]$ with a hard edge at $u=1$:

$$\kappa\,\mathrm{PV}\!\!\int\!\frac{\sigma(u')\,du'}{u-u'}+\frac{1-\kappa}{u}+2Y=0 .$$

With $\varepsilon=1-\kappa$, the Brezin–Gross condition gives $\sqrt c=\varepsilon/2\omega$, and $\omega\in(\varepsilon,1)$ solves

$$4t^2\,\omega\,(1-\omega^2)^2=(\omega-\varepsilon)(1-\varepsilon\omega).\tag{4.1}$$

Then $\tfrac1N\langle\operatorname{Re}\operatorname{Tr}X\rangle=t(1-\omega^2)+\dfrac{(\omega-\varepsilon)^2}{4t(1-\omega^2)}$, this expression is stationary in $\omega$ on (4.1), and
(3.3) gives the exponent at the quantile $\kappa$:

$$\boxed{\ \gamma(\kappa)=\sigma_H^2\,(1-\kappa)+\frac D2\cdot\frac{\omega-\varepsilon}{1-\omega^2},\qquad\varepsilon=1-\kappa\ }\tag{4.2}$$

At finite $N$, $\gamma_j\approx\gamma(\kappa_j)$ with $\kappa_j=(j-\tfrac12)/N$; the density of exponents is $-d\kappa/d\gamma$.

* *Top*, $\kappa\to0$: $\omega\to1$ and $\gamma\to\sigma_H^2-\tfrac D4+\sqrt{\tfrac{D^2}{16}+\xi_0^2}$, the main-note value.
* *Bottom, weak phase*, $\kappa=1$, $t>\tfrac12$: $\omega^2=1-\tfrac1{2t}$, so $\omega=m_c$ and $\gamma=Dt\,m_c=\sqrt{\xi_0(\xi_0-D/2)}$. This is a second
  derivation of the boxed result above, without free probability.
* *Bottom, strong phase*, $\kappa\to1$, $t<\tfrac12$: $\omega\approx\varepsilon/(1-4t^2)$, $c\to(1-4t^2)^2/4$, and

$$\gamma\approx(1-\kappa)\Big[\sigma_H^2+\frac{2Dt^2}{1-4t^2}\Big],\qquad\text{so}\qquad N\gamma_N\to\frac{\sigma_H^2}2+\frac{Dt^2}{1-4t^2}.$$

  So $\gamma_N\to0$ analytically (this closes the strong-phase case left open above), and the coefficient
  is identical to (5.3) for $\Xi=\xi_0I$, which was obtained there from the diffusion constant.
* *At the transition*, $t=\tfrac12$: $\omega\approx(\varepsilon/2)^{1/3}$ and $\gamma\approx\tfrac D2\,(\varepsilon/2)^{1/3}$.

Comparison with simulated spectra: Appendix B.10.

### 4.2 The crossover at $\xi_0=D/2$

Matching the two sides, $\gamma_N\approx D\sqrt{x'/2}$ for $x'=t-\tfrac12>0$ and $\gamma_N\approx D/(16N\lvert x'\rvert)$ for $x'<0$, fixes the
scaling form

$$\gamma_N\simeq D\,N^{-1/3}\,f\big(N^{2/3}(t-\tfrac12)\big),\qquad f(x)\to\sqrt{x/2}\ \ (x\to+\infty),\qquad f(x)\to\frac1{16\lvert x\rvert}\ \ (x\to-\infty).$$

The window $\lvert t-\tfrac12\rvert\sim N^{-2/3}$ is the double-scaling window of the GWW transition. Inserting
$\varepsilon=1/2N$ in (4.1)–(4.2) gives a mean-field estimate of $f$ with both limits correct:

$$32\,f_{\mathrm{sc}}^3-16\,x\,f_{\mathrm{sc}}-1=0,\qquad f_{\mathrm{sc}}(0)=32^{-1/3}\approx0.315 .\tag{4.3}$$

This is the saddle density evaluated at the last quantile. Inside the window the fluctuations of the
last exponent are of the same order as its mean, so $f_{\mathrm{sc}}$ is not the exact scaling function; that
function is expected to involve Painlevé II (a guess from the GWW double scaling) and is not derived here. Simulations: Appendix B.10.

## 5. General $\Xi$: the bottom formula and a bottom-edge transition

Notation: $\nu_+$ is the law of the singular values $\xi\ge0$ of $\Xi$, $\nu$ its symmetrisation (the spectral
law of $S$), $w_N=(y,Uy)/\sqrt2$ the bottom flag vector in $\mathbb C^{2N}$, and $M_N(ds)=\langle w_N,E_S(ds)\,w_N\rangle$ its
spectral measure on $S$. The top vector has $M_1(ds)=(D/2)\,\nu(ds)/(a_\ast-s)$ (main note). $c$ and
$s_i=\sqrt{\xi_i^2/D^2+c}$ are the Brezin–Gross quantities of §1.2.

**Result** (large $N$; derived in §6 by a diagrammatic argument, not proved).

* **Weak phase**, $\int d\nu_+/\xi\le2/D$ ($c=0$). Let $g\in[0,\xi_{\min})$ solve

$$\boxed{\ \int d\nu_+(\xi)\,\frac{\xi}{\xi^2-g^2}=\frac2D\ }\tag{5.1}$$

  Then $\gamma_N\to g$ and

$$M_N(ds)=\frac D2\,\frac{\nu(ds)}{\lvert s-g\rvert}.\tag{5.2}$$

  The normalisation of $M_N$ is (5.1), and $\int s\,M_N=g$ holds identically.
* **Strong phase**, $\int d\nu_+/\xi>2/D$ ($c>0$). There is no root, $\gamma_N\to0$, and

$$M_N(ds)=\frac D2\,\frac{\nu(ds)}{\sqrt{s^2+cD^2}},\qquad N\gamma_N\to\frac1{2\ell_{\mathrm{eff}}},\qquad\frac1{\ell_{\mathrm{eff}}}=\frac{D}{c\,\tfrac1N\sum_is_i^{-3}}+\frac{\sigma_H^2-\sigma_A^2}2 .\tag{5.3}$$

  The normalisation of $M_N$ is the Brezin–Gross condition $\tfrac1N\sum_i1/s_i=2$. At $\Xi=0$, $\ell_{\mathrm{eff}}=\ell$.
  For $\Xi=\xi_0I$: $N\gamma_N\to\dfrac{D}{4(1-4t^2)}+\dfrac{\sigma_H^2-\sigma_A^2}4$, $t=\xi_0/D$.
* **Bottom edge.** If the left side of (5.1) is still below $2/D$ as $g\to\xi_{\min}$, then $\gamma_N\to\xi_{\min}$, with
  a condensate on the weakest channel. For one weak channel $\xi_o$ below a bulk with root $g_\ast$:

$$\gamma_N\to\min(g_\ast,\xi_o),\qquad\text{overlap}\to1-\frac D2\int d\nu_+\,\frac{\xi}{\xi^2-\xi_o^2}\quad(\xi_o<g_\ast).\tag{5.4}$$

**Remarks.**

* *Mirror of the top.* The top result is $\gamma_1-(\sigma_H^2-D/2)=\max(a_\ast,\xi_1)$ with $\int d\nu(s)/(a_\ast-s)=2/D$.
  Equation (5.1) is $\int d\nu(s)/\lvert s-g\rvert=2/D$: the same equation $\int d\nu(s)/\lvert s-a\rvert=2/D$, solved above the
  spectrum of $S$ for the top ($a=a_\ast$) and inside its gap for the bottom ($a=g$).
* *Equipartition.* (5.2) says that every channel has the same local Rayleigh quotient,
  $\langle w_N,\Pi_iS\,w_N\rangle=g\,\langle w_N,\Pi_iw_N\rangle$, with channel weight $\langle w_N,\Pi_iw_N\rangle=(D/N)\,\xi_i/(\xi_i^2-g^2)$ ($\Pi_i$ projects
  on the two modes $\pm\xi_i$ of channel $i$). The top vector has no such property.
* *Uniform coupling.* For $\Xi=\xi_0I$, (5.1) gives $g^2=\xi_0^2-D\xi_0/2$, the result of §4 and Appendix C, and (5.3)
  gives $N\gamma_N\to\sigma_H^2/2+Dt^2/(1-4t^2)$, the result of §4.1. So for uniform coupling both phases of §5,
  including the dependence on $\sigma_A$, follow from the exact formula (3.3) without the assumptions of §6.5.
* *Both phases at once.* With $r_i=Ds_i=\sqrt{\xi_i^2+cD^2}$: $\tfrac D2\int d\nu_+\,r/(r^2-g^2)=1$ and $c\,g=0$.

Numerical tests: Appendix B.7 (value of $\gamma_N$, weights, bottom edge), B.8 (the weights step of
§6.3) and B.9 (the $1/N$ coefficient). The predictions were fixed before the runs.

## 6. Derivation of §5: the two-sided Green's function

The transfer equation is the band-centre equation of a disordered wire. At large $N$ the mean of its
Green's function is given by the self-consistent Born approximation (SCBA) and its second moment by
the ladder sum (the diffuson). The first reproduces the Brezin–Gross condition, the second gives
(5.1)–(5.4). This is a derivation by large-$N$ diagrammatics; its assumptions are listed in §6.5 and the
algebra is in Appendix D.

### 6.1 Setup

Write $x$ for the position along the wire and $dX=d\mathcal H+d\mathcal A$. The equation
$\partial_x\psi=(S+\dot X)\psi$ is $H\psi=0$ for the Hermitian operator $H=i\Sigma\,\partial_x-i\Sigma(S+\dot X)$: $N$ right movers and
$N$ left movers, coupled by the mass matrix $\Xi$ and by white-noise disorder. An energy $E$ replaces
$S$ by $S-iE\Sigma$. The clean wire is an insulator with gaps $\xi_i$.

Let $L(x)$ be the Lagrangian plane of §1.1 (solutions decaying to the left; a function of the
disorder at $x'<x$), and $L_+(x)$ the plane of solutions decaying to the right (a function of the
disorder at $x'>x$, hence independent of $L(x)$). Let $\Pi_-$ be the projector on $L$ along $L_+$ and
$\Pi_+=1-\Pi_-$. The Green's function, defined by $(\partial_x-S-\dot X)\,\mathcal G(x,x')=\delta(x-x')$ and decay at both ends, is

$$\mathcal G(x,x')=\begin{cases}\ \ T(x,x')\,\Pi_+(x')&x>x'\\ -T(x,x')\,\Pi_-(x')&x<x'\end{cases}\qquad\lVert\mathcal G(x,x')\rVert\sim e^{-\gamma_N\lvert x-x'\rvert}.\tag{6.1}$$

The decay rate is $\gamma_N$ because that is the slowest rate inside $L_+$ going forward and inside $L$ going
backward.

### 6.2 The mean: SCBA is the Brezin–Gross condition

The disorder has the index structure of a Gaussian unitary matrix ($\mathbb E\lvert dB_{ij}\rvert^2=\sigma_H^2dt/N$), so at large $N$
only non-crossing diagrams contribute (Feynman rules and sample diagrams: Appendix D.8). For white noise the self-energy is local, and the mean
$\bar{\mathcal G}=\mathbb E\,\mathcal G$ is the Green's function of a constant generator $\bar S$:

$$\bar S=S+\tfrac12\,\mathbb E\big[dX\,(\Pi_+-\Pi_-)\,dX\big]/dx,\qquad\Pi_+-\Pi_-=-\operatorname{sgn}\bar S .$$

(For the one-sided propagator $T$ the bracket is $1$ and this is the Itô drift.) The solution is
$\bar S=S-\eta\,\Sigma$ with (Appendix D.1)

$$\eta=\frac D2\cdot\frac1N\sum_i\frac{\eta}{\sqrt{\xi_i^2+\eta^2}}.\tag{6.2}$$

Either $\eta=0$, or $\tfrac D2\cdot\tfrac1N\sum_i(\xi_i^2+\eta^2)^{-1/2}=1$, which has a solution iff $\int d\nu_+/\xi>2/D$. With $\eta=D\sqrt c$ this
is the Brezin–Gross condition of §1.2, and $\sqrt{\xi_i^2+\eta^2}=Ds_i$. So:

* weak phase $=$ insulator: $\eta=0$, the mean Green's function is the clean one;
* strong phase $=$ metal: $\eta=D\sqrt c$ is the self-energy at the band centre, and $2\sqrt c$ is the density of
  states there relative to the wire with $\Xi=0$.

### 6.3 The second moment: the diffuson gives $g$

Let $\mathcal R(x)=\mathbb E\big[\mathcal G(x,0)\,\rho\,\mathcal G(x,0)^\dagger\big]$ for a source $\rho$. The non-crossing diagrams are the ladder

$$\mathcal R(x)=\bar{\mathcal G}(x)\rho\,\bar{\mathcal G}(x)^\dagger+\int dx'\ \bar{\mathcal G}(x-x')\,\mathcal N[\mathcal R(x')]\,\bar{\mathcal G}(x-x')^\dagger,\qquad\mathcal N[\mathcal R]=\mathbb E\big[dX\,\mathcal R\,dX^\dagger\big]/dx .\tag{6.3}$$

$\mathcal N[\mathcal R]$ is a multiple of the identity in each of the two $N\times N$ blocks (Appendix D.1). The diagrams
are drawn in Appendix D.8.

**Weak phase.** $\bar{\mathcal G}(z)=\operatorname{sgn}(z)\,e^{-\lvert S\rvert\lvert z\rvert}E_{\mp}$, where $E_\pm=E_S(\pm s>0)$ and the lower sign is for $z>0$. Only
$n(x)=\operatorname{Tr}\mathcal R(x)$ feeds back:

$$n(x)=n_0(x)+\frac D2\int dx'\,\Big[\frac1N\sum_ie^{-2\xi_i\lvert x-x'\rvert}\Big]\,n(x').\tag{6.4}$$

Away from the source $n\propto e^{-2g\lvert x\rvert}$ with $1=\tfrac D2\int d\nu_+(\xi)\int dz\,e^{-2\xi\lvert z\rvert+2gz}$, which is (5.1). By (6.1) and
assumption 2 below, $\gamma_N\to g$.

*Weights.* The last rung of the ladder gives the profile of the mode. For $x<0$ it is
$\mathcal R\propto\tfrac D{4N}\big[E_+/(\lvert S\rvert-g)+E_-/(\lvert S\rvert+g)\big]$, the second moment of the direction $e(x)\in L(x)$ of the columns of
$\mathcal G(x,0)$. This $e$ is the direction of $L$ least expanded over the future, and $w_N$ is the direction least
expanded over the past. $U$ is a reversible diffusion, and time reversal maps one to the other in
law (Appendix D.3). Hence $w_N$ has the weights (5.2) in the average weighted by the intensity (proved,
Appendix E.3); removing the weight is assumption 3. The consequence that $\Pi_-^\dagger w_N$ has the same
weights as $w_N$ holds numerically to three digits (Appendix B.8).

*Bottom edge.* If one channel has $\xi_o<g$, the unscattered term $\bar{\mathcal G}\rho\bar{\mathcal G}^\dagger\sim e^{-2\xi_ox}$ decays more slowly
than the ladder. The rate is then $\min(g,\xi_o)$, and the unscattered fraction of $n$ is the overlap in (5.4).

*Top exponent.* The same ladder with the one-sided propagator $\theta(z)e^{Sz}$ in place of $\bar{\mathcal G}$ gives
$\int d\nu(s)/(a_\ast-s)=2/D$.

### 6.4 Strong phase: diffusion and the $1/N$ coefficient

With $\eta>0$, $\bar{\mathcal G}(z)=\operatorname{sgn}(z)\,e^{-r\lvert z\rvert}\,\tfrac12\big(1-\operatorname{sgn}(z)\,\bar S/r\big)$, $r=\sqrt{\Xi^2+\eta^2}$. Equation (6.4) at $g=0$ becomes
$1=\tfrac D2\cdot\tfrac1N\sum_i1/r_i$, which is (6.2): the diffuson is massless, so $\gamma_N\to0$, and its profile is
$\tfrac D{4N}\,r^{-1}$ on both $E_\pm$, the weights in (5.3).

At next order in gradients the ladder gives Fick's law for $n$ and the conserved current $j=\operatorname{Tr}\Sigma\mathcal R$
(Appendix D.2):

$$j=-\mathcal D\,\partial_xn,\qquad\mathcal D=\frac{\tfrac14\,\eta D\,\langle r^{-3}\rangle}{1+\tfrac12\,\eta^2\langle r^{-3}\rangle(\sigma_H^2-\sigma_A^2)},\qquad\langle r^{-3}\rangle=\frac1N\sum_ir_i^{-3}.$$

With the Einstein relation (density of states $2\eta/D$ per channel, §6.2) the Ohmic conductance of a
length $L$ is $N\ell_{\mathrm{eff}}/L$ with $\ell_{\mathrm{eff}}=2\mathcal D\cdot2\eta/D$. A diffusive wire of the unitary class with mean free path
$\ell_{\mathrm{eff}}$ has $\gamma_N=1/(2N\ell_{\mathrm{eff}})$ (the DMPK ladder of §1.3). This is (5.3).

### 6.5 What is assumed

1. Non-crossing diagrams (SCBA and ladder) are exact as $N\to\infty$. This is standard for $N$-orbital
   models and is not proved here; Appendix D.7 gives the power counting.
2. $2\gamma_N$ is the decay rate of the second moment $\mathbb E\lVert\mathcal G\rVert^2$: the typical intensity decays like the
   averaged one. One half is proved: $\gamma_N\ge\sigma_H^2/2N+g_n$ at every $N$ (Corollary E.2). The other half is
   equivalent to (E.4): the local mass $\langle w_N,Sw_N\rangle$ seen by the mode, averaged along the wire, does not
   fluctuate. Not proved; its variance is $O(1/N)$ numerically (E.5).
3. For the weights of $w_N$: the time-reversal step is proved (Proposition E.3). What remains is the
   same statement as in 2, that the average weighted by the intensity equals the plain one.
4. For $\ell_{\mathrm{eff}}$: the Einstein relation, and DMPK universality of the diffusive wire (tested, B.9).

The value of $\gamma_N$ in the weak phase needs only 1 and 2. Appendix E has the proofs and the physical
picture behind 2 and 3. A direct derivation from the SDE of
$(w_N,U)$ is still missing; Appendix D.4 states the identity it would have to produce.

### 6.6 Energy dependence

Away from the band centre $S\to S-iE\Sigma$. The SCBA solution is $\bar S=S-iz\Sigma$ with

$$z=E+\frac D2\int d\nu_+(\xi)\,\frac{z}{\sqrt{\xi^2-z^2}} .\tag{6.5}$$

At $E=0$, $z=i\eta$ and (6.5) is (6.2). The density of states per channel is $(2/D)\operatorname{Im}z$. In the weak
phase there is a gap $\lvert E\rvert<E_g$ in which $z$ is real. There $\bar S^2=r^2$ with $r_i=\sqrt{\xi_i^2-z^2}$, the kernel of (6.4)
becomes $(\xi_i^2/r_i^2)\,e^{-2r_i\lvert x-x'\rvert}$, and $\gamma_N(E)\to g$ with

$$\frac D2\int d\nu_+(\xi)\,\frac{\xi^2}{r\,(r^2-g^2)}=1 .\tag{6.6}$$

The gap edge is where $dE/dz=0$ in (6.5), i.e. $\tfrac D2\int d\nu_+\,\xi^2/r^3=1$. This is (6.6) at $g=0$: the exponent
vanishes exactly where the density of states appears. For $\Xi=\xi_0I$,

$$g^2=r^2-\frac{D\xi_0^2}{2r},\qquad E_g=\xi_0\Big[1-\Big(\frac D{2\xi_0}\Big)^{2/3}\Big]^{3/2},$$

the form of the Abrikosov–Gor'kov gap. Above $E_g$ the wire is a diffusive metal and $\gamma_N=O(1/N)$; its
coefficient at $E\neq0$ is not derived. Test: Appendix B.11.

## 7. Next steps

1. The exact scaling function $f$ of the crossover (§4.2): the $O(N)$ term of $\ln(Z_{\mathrm{BGW}}^2/\mathcal Z_{N,N-1})$ in the
   double-scaling window, or the $1/N$ corrections to the ladder of §6. A determinantal form of (3.2)
   would help. Larger $N$ is needed to see the collapse (B.10).
2. For §6: a proof that non-crossing diagrams are exact here (D.7 is only power counting); a proof of
   (E.4), i.e. that $\sigma_\varphi^2\to0$ and the same for the tilted processes; assumption 4 for general $\Xi$; a
   direct derivation of the closure identity from the SDE (D.4).
3. Energy dependence (§6.6): the $1/N$ coefficient in the metal at $E\neq0$; the rounding of the gap edge at
   finite $N$.
4. The density of exponents for general $\Xi$ (§4.1 is for $\Xi=\xi_0I$ only).
5. Other classes. In AI, $U=U^T$ (COE-type BGW). In AII, $U$ is self-dual. The Lagrangian
   reduction should hold, with $\beta$-dependent Gibbs weights.

## 8. Related work

From a literature search on 2026-12-18. The references were opened by a search agent; apart from
Grabsch's paper I have not re-read them myself, so check details before citing.

**Closest.**

* A. Grabsch, *Exact Lyapunov spectrum and localization length of the multichannel disordered
  Schrödinger equation*, arXiv:2611.34455 (Nov 2026). Class A, $H=-d^2/dx^2+W(x)$ with matrix
  white noise. Uses a QR-modified Riccati matrix with $\gamma_k=\langle Y_{kk}\rangle$ (the analogue of the flag
  formula in §1.3) and gets every exponent exactly. At large $N$ the smallest exponent is
  $\sqrt{d^2-J^2/(4d)}$ below a critical energy and 0 above, vanishing with exponent 1/4 and an
  $N^{-1/5}$ Painlevé-I crossover. Hermitian Riccati matrix; no Dirac mass, no unitary
  reflection matrix, no Gross–Witten law. **This is the main overlap and the source of the
  method of §2–3** (finite-$N$ formulas for all $\gamma_k$ as log-ratios of partition functions).
* Y. Fyodorov, P. Le Doussal, arXiv:2610.27154; Y. Fyodorov, arXiv:2611.21067; Fyodorov,
  Le Doussal, Ossipov, J. Math. Phys. 67, 103301 (2026). Same Schrödinger model: stationary
  Riccati law, density of states, sum of exponents. No individual exponents.
* T. Misirpashaev, J. Paasschens, C. Beenakker, Physica A 236, 189 (1997). Multimode guide with
  absorption: $\ell/\xi=\sqrt{\lvert\gamma\rvert(2+\lvert\gamma\rvert)}+O(1/N)$, plus an exact sum rule. The same square-root
  structure, with absorption in place of the Bragg coupling.
* C. Beenakker, J. Paasschens, P. Brouwer, PRL 76, 1368 (1996). Reflection eigenvalues of an
  absorbing guide follow a Laguerre ensemble: the non-compact twin of the BGW law of §1.

**Chiral and BdG wires with a mean mass.** Brouwer, Mudry, Simons, Altland, PRL 81, 862 (1998);
Grabsch, Texier, EPL 116, 17004 (2016); and later topological-wire papers. There a mass shifts
the equally spaced ladder rigidly, $\gamma_n\propto\mu-(\beta/2)(N-2n+1)$, and exponents cross zero one at
a time. Class A is different because of the mirror images.

**Not found.** A class-A DMPK equation with uniform coherent backscattering; any appearance of
the Gross–Witten–Wadia or Brezin–Gross–Witten model as a reflection-matrix law or in a
Lyapunov spectrum; an explicit statement that the flow on the Lagrangian Grassmannian has
exponents $-(\gamma_i+\gamma_j)$ (it should follow from M. Liao, Trans. AMS 341, 253 (1994), and
San Martin–Seco, arXiv:0709.3278).

**Assessment.** The BGW reflection law, the $\Gamma_N$ sum rule in this form, the block law (2.1), and the
formula $\gamma_N\to\sqrt{\xi_0(\xi_0-D/2)}$ appear to be new. The phenomenon (a large-$N$ square-root gap in the
smallest exponent) is not: Grabsch's paper has it for the Schrödinger case.

## Appendix A. Proof of the block stationary law (2.1)

Setting: $\Xi=\xi_0I$, $1\le k\le N$, $s=D/N$, $\beta=2\xi_0/s=2Nt$. Throughout, $\{E_a\}$ is a basis of $u(n)$
(anti-Hermitian $n\times n$ matrices) orthonormal for $\langle A,B\rangle=-\operatorname{Tr}AB$. It satisfies the completeness relations

$$\sum_aE_a\,A\,E_a=-\operatorname{Tr}(A)\,1,\qquad\sum_aE_a^2=-n\,1,\qquad\sum_a\operatorname{Tr}(E_aA)\operatorname{Tr}(E_aB)=-\operatorname{Tr}(AB).\tag{A.1}$$

Numerical checks of the formulas of this appendix: Appendix B.5.

### A.1 The state space

Let $F_k$ ($N\times k$, orthonormal columns) span the top $k$ flag directions inside the Lagrangian plane,
and $C_k=UF_k$. The columns of $\binom{F_k}{C_k}$ span an isotropic $k$-plane of $\mathbb C^{2N}$, and every isotropic
$k$-plane arises this way, with $(F_k,C_k)$ unique up to $(F_k,C_k)\to(F_kg,C_kg)$, $g\in U(k)$. So the state
space is

$$\mathcal G_k=\{\text{isotropic }k\text{-planes}\}=\{(F_k,C_k)\}/U(k),\qquad X=F_k^\dagger C_k\ \ (\text{up to }X\to g^\dagger Xg).$$

The transfer matrix acts linearly on planes, so the process on $\mathcal G_k$ is Markov. This is the closure of §1.4.
$K=U(N)\times U(N)$ acts transitively by $(g_1,g_2):(F_k,C_k)\to(g_1F_k,g_2C_k)$, under which

$$X\ \to\ F_k^\dagger g_1^\dagger g_2\,C_k .\tag{A.2}$$

Let $m_k$ be the $K$-invariant probability measure on $\mathcal G_k$; $\mu_k$ is the law of $X$ under $m_k$. We look for
the stationary density $\varrho$ with respect to $m_k$ in the form $\varrho=P(X)$ with $P$ conjugation invariant.

### A.2 The noise generator is the $K$-Laplacian

The Stratonovich equation $dT=(S\,dt+\circ d\mathcal H+\circ d\mathcal A)T$ induces on any $G$-homogeneous space ($G=U(N,N)$)
the generator

$$L=L_0+V_S,\qquad L_0=\frac{\sigma_H^2}{2N}\sum_{Y}V_Y^2+\frac{\sigma_A^2}{2N}\sum_{Z}V_Z^2,$$

where $V_Y$ is the fundamental vector field of $Y$, the $Y$ run over a basis of $\mathfrak p$ (Hermitian
off-diagonal blocks) orthonormal for $\operatorname{Tr}Y^2$, and the $Z$ over a basis of $\mathfrak k=u(N)\oplus u(N)$ orthonormal for
$-\operatorname{Tr}Z^2$. These normalisations are exactly $\mathbb E\lvert dB_{ij}\rvert^2=\sigma_H^2dt/N$ and
$\mathbb E[d\alpha_{ij}d\alpha_{pq}]=-\sigma_A^2\delta_{iq}\delta_{jp}dt/N$.

**Lemma A.1.** On functions on $G/P$, for any parabolic subgroup $P$ containing a minimal parabolic $MAN$,

$$\sum_{Y\in\mathfrak p}V_Y^2=\sum_{Z\in\mathfrak k}V_Z^2,\qquad\text{hence}\qquad L_0=\frac D{2N}\sum_{Z\in\mathfrak k}V_Z^2 .$$

*Proof.* $\Omega=\sum_YY^2-\sum_ZZ^2$ is the Casimir element of the invariant form $\operatorname{Tr}(AB)$ on $u(N,N)$. It is
central, so it acts on functions on $G$ by the same operator through left- or right-invariant fields.
In a basis adapted to $\mathfrak g=\bar{\mathfrak n}\oplus\mathfrak m\oplus\mathfrak a\oplus\mathfrak n$,

$$\Omega=\sum_iH_i^2+\Omega_{\mathfrak m}+\sum_{\alpha>0}\sum_j\big(2E^{\alpha,j}E_{\alpha,j}+[E_{\alpha,j},E^{\alpha,j}]\big),\qquad E_{\alpha,j}\in\mathfrak g_\alpha,\ E^{\alpha,j}\in\mathfrak g_{-\alpha},$$

and $[E_{\alpha,j},E^{\alpha,j}]\in\mathfrak m\oplus\mathfrak a$. So $\Omega\in U(\mathfrak g)\,(\mathfrak m\oplus\mathfrak a\oplus\mathfrak n)$: as a left-invariant operator it
annihilates every function that is right-invariant under $MAN$, in particular every function on $G/P$.
Fundamental fields are right-invariant fields restricted to such functions. $\blacksquare$

Consequences, with $P$ the stabiliser of an isotropic $k$-plane:

* $L_0$ is a sum of squares of Killing fields of the $K$-invariant metric. So **$m_k$ is stationary at
  $\xi_0=0$ and $L_0$ is symmetric in $L^2(m_k)$.** (The noise process is Brownian motion on $\mathcal G_k$ for the
  $K$-Laplacian; it is reversible although the $k=1$ diffusion of §1.4 looks irreversible in the
  coordinate $x$.)
* Only $D=\sigma_H^2+\sigma_A^2$ enters.
* By (A.2), on a function $\phi(X)$ lifted to pairs $(F_k,C_k)$, both factors of $K$ act through
  $X\to F_k^\dagger e^{\varepsilon a}C_k$, $a\in u(N)$, and

$$L_0\phi=s\sum_a\frac{d^2}{d\varepsilon^2}\Big|_0\phi\big(F_k^\dagger e^{\varepsilon E_a}C_k\big),\qquad s=\frac DN .\tag{A.3}$$

### A.3 The drift field and its divergence

$S$ acts on the plane by $\delta\binom{F_k}{C_k}=\xi_0\binom{C_k}{F_k}$ modulo the plane itself. Keeping the columns orthonormal,

$$\delta F_k=\xi_0\big[C_k-F_k\tfrac{X+X^\dagger}2\big]+F_k\omega,\qquad\delta C_k=\xi_0\big[F_k-C_k\tfrac{X+X^\dagger}2\big]+C_k\omega,$$

with $\omega\in u(k)$ an arbitrary gauge term (a vertical direction of $(F_k,C_k)\to\mathcal G_k$). Then

$$\delta X=\xi_0\Big[2-X^2-\tfrac12\big(X^\dagger X+XX^\dagger\big)\Big]+[X,\omega].$$

Two gauges are used below. $\omega=0$ is the symmetric gauge. $\omega=-\tfrac{\xi_0}2(X-X^\dagger)$ gives $F_k^\dagger\delta F_k=0$,
$\delta F_k=\xi_0(C_k-F_kX)$, $\delta C_k=\xi_0(F_k-C_kX)$ and

$$\delta X=\xi_0\,B(X),\qquad B(X)=2-X^2-X^\dagger X .\tag{A.4}$$

On conjugation-invariant functions the two agree.

**Lemma A.2.** $\operatorname{div}_{m_k}V_S=-(4N-2k)\,\xi_0\operatorname{Re}\operatorname{Tr}X$.

*Proof.* Lift to $K\ni(F,C)$ (full unitaries whose first $k$ columns are $F_k$, $C_k$); $\mathcal G_k=K/H$ with
$H=U(k)_{\mathrm{diag}}\times U(N-k)\times U(N-k)$. The divergence of a vector field on $K/H$ with respect to $m_k$ equals
the Haar divergence of any $H$-equivariant lift (a vertical equivariant field acts on each fibre by a
left translation of $H$ and preserves Haar measure). Take $\omega=0$ and the lift $\delta F=F\,\omega_F$, $\delta C=C\,\omega_C$
with, for $Y=F^\dagger C$ and $\Pi_k=\operatorname{diag}(1_k,0)$, $\Pi_\perp=1-\Pi_k$,

$$\omega_F=\xi_0\Big[\tfrac12\Pi_k(Y-Y^\dagger)\Pi_k+\Pi_\perp Y\Pi_k-\Pi_kY^\dagger\Pi_\perp\Big],\qquad\omega_C=\omega_F\big|_{Y\leftrightarrow Y^\dagger}.$$

Left-invariant frame fields $FE_a$ are divergence free, so $\operatorname{div}=-\sum_a\operatorname{Tr}(E_a\,\partial^F_a\omega_F)-\sum_a\operatorname{Tr}(E_a\,\partial^C_a\omega_C)$.
Under $F\to Fe^{\varepsilon E}$: $\delta Y=-EY$, $\delta Y^\dagger=Y^\dagger E$, so

$$-\sum_a\operatorname{Tr}(E_a\partial_a^F\omega_F)=\xi_0\sum_a\Big[\tfrac12\operatorname{Tr}(E\Pi_kEY\Pi_k)+\tfrac12\operatorname{Tr}(E\Pi_kY^\dagger E\Pi_k)+\operatorname{Tr}(E\Pi_\perp EY\Pi_k)+\operatorname{Tr}(E\Pi_kY^\dagger E\Pi_\perp)\Big].$$

By (A.1) the four terms are $-\tfrac k2\operatorname{Tr}X$, $-\tfrac k2\operatorname{Tr}X^\dagger$, $-(N-k)\operatorname{Tr}X$, $-(N-k)\operatorname{Tr}X^\dagger$, in total
$-(2N-k)\,\xi_0\operatorname{Re}\operatorname{Tr}X$. The $C$ part gives the same by the symmetry $F\leftrightarrow C$, $Y\leftrightarrow Y^\dagger$. $\blacksquare$

(In Lie-theoretic terms the coefficient is $2\rho_P$ on the first $k$ coordinates: the average of
$4N-4j+2$ over $j\le k$.)

### A.4 The stationarity equation and plane waves

Since $L=L_0+V_S$ with $L_0$ symmetric, a density $\varrho$ with respect to $m_k$ is stationary iff

$$L^\dagger\varrho=L_0\varrho-V_S\varrho+(4N-2k)\,\xi_0\operatorname{Re}\operatorname{Tr}X\cdot\varrho=0 .\tag{A.5}$$

$L$ is elliptic on the compact manifold $\mathcal G_k$ ($K$ is transitive), so the stationary law is unique.

For a $k\times k$ matrix $h$ let $e_h=\exp(\operatorname{Re}\operatorname{Tr}hX)$, a function of $(F_k,C_k)$. With $A=C_khF_k^\dagger$ one has
$\operatorname{Tr}(hF_k^\dagger aC_k)=\operatorname{Tr}(aA)$, $\operatorname{Re}\operatorname{Tr}(aA)=\tfrac12\operatorname{Tr}(a(A-A^\dagger))$, $\operatorname{Tr}A^\dagger A=\operatorname{Tr}h^\dagger h$, $\operatorname{Tr}A^2=\operatorname{Tr}(hXhX)$. So by (A.3) and (A.1),

$$\frac{L_0e_h}{e_h}=s\sum_a\Big[\operatorname{Re}\operatorname{Tr}(hF_k^\dagger E_a^2C_k)+\big(\operatorname{Re}\operatorname{Tr}E_aA\big)^2\Big]=-D\operatorname{Re}\operatorname{Tr}(hX)+\frac s2\Big(\operatorname{Tr}h^\dagger h-\operatorname{Re}\operatorname{Tr}(hXhX)\Big).$$

With the lift (A.4), $V_Se_h=\xi_0\operatorname{Re}\operatorname{Tr}(hB)\,e_h$. Hence $L^\dagger e_h=T_h\,e_h$ with

$$T_h(X)=-D\operatorname{Re}\operatorname{Tr}(hX)+\frac s2\Big(\operatorname{Tr}h^\dagger h-\operatorname{Re}\operatorname{Tr}(hXhX)\Big)-\xi_0\operatorname{Re}\operatorname{Tr}\big(h(2-X^2-X^\dagger X)\big)+(4N-2k)\,\xi_0\operatorname{Re}\operatorname{Tr}X .\tag{A.6}$$

The individual $e_h$ are not conjugation invariant; (A.6) is used only inside the invariant
superposition (2.1), where the choice of lift does not matter.

### A.5 The total-derivative lemma

Let $V\in U(k)$, $u=1+V$, $h=\beta u$, and

$$w(V)=\lvert\det u\rvert^{2(N-k)},\qquad e(V)=e^{\beta\operatorname{Re}\operatorname{Tr}(uX)},\qquad G=(Xu)^\dagger-Xu,\qquad\xi(V)=VG .$$

$G$ is anti-Hermitian, so $\xi$ is a tangent vector field on $U(k)$.

**Lemma A.3.** $\ T_{\beta u}(X)\,w\,e=\xi_0\operatorname{div}_{U(k)}(w\,e\,\xi)$, i.e.

$$\frac{T_{\beta u}}{\xi_0}=\underbrace{\beta\operatorname{Re}\operatorname{Tr}(VG\,X)}_{\xi\cdot\nabla\ln e}+\underbrace{2(N-k)\operatorname{Re}\operatorname{Tr}(u^{-1}VG)}_{\xi\cdot\nabla\ln w}+\operatorname{div}\xi .$$

*Proof.* Since $V$ is unitary and commutes with $u$,

$$u^\dagger u=u+u^\dagger,\qquad Vu^\dagger=u,\qquad u^{-1}+u^{-\dagger}=1 .\tag{A.7}$$

Left side. Insert $h=\beta u$, $s\beta=2\xi_0$, $D\beta=2N\xi_0$ in (A.6), and use $\operatorname{Tr}u^\dagger u=2\operatorname{Re}\operatorname{Tr}u$:

$$\frac{T_{\beta u}}{\xi_0}=\beta\Big[\operatorname{Re}\operatorname{Tr}(uX^2)+\operatorname{Re}\operatorname{Tr}(uX^\dagger X)-\operatorname{Re}\operatorname{Tr}(uXuX)\Big]-2N\operatorname{Re}\operatorname{Tr}(uX)+(4N-2k)\operatorname{Re}\operatorname{Tr}X .$$

(i) *Exponential term.* $\operatorname{Tr}(VGX)=\operatorname{Tr}(Vu^\dagger X^\dagger X)-\operatorname{Tr}(VXuX)=\operatorname{Tr}(uX^\dagger X)-\operatorname{Tr}(uXVX)$, and $V=u-1$, so

$$\operatorname{Tr}(VGX)=\operatorname{Tr}(uX^\dagger X)-\operatorname{Tr}(uXuX)+\operatorname{Tr}(uX^2).$$

This is the $\beta$ bracket.

(ii) *Weight term.* By (A.7), $u^{-1}=\tfrac12+\mathcal K$ with $\mathcal K$ anti-Hermitian, and $u^{-1}V=1-u^{-1}=\tfrac12-\mathcal K$.
$\operatorname{Tr}G$ is imaginary and $\operatorname{Tr}(\mathcal KG)$ is real, so $\operatorname{Re}\operatorname{Tr}(u^{-1}VG)=-\operatorname{Tr}(\mathcal KG)$. Next,
$\operatorname{Tr}(\mathcal Ku^\dagger X^\dagger)=\overline{\operatorname{Tr}(Xu\mathcal K^\dagger)}=-\overline{\operatorname{Tr}(\mathcal KXu)}$, so $\operatorname{Tr}(\mathcal KG)=-2\operatorname{Re}\operatorname{Tr}(u\mathcal KX)$, and $u\mathcal K=1-\tfrac u2$. Hence

$$2(N-k)\operatorname{Re}\operatorname{Tr}(u^{-1}VG)=(4N-4k)\operatorname{Re}\operatorname{Tr}X-(2N-2k)\operatorname{Re}\operatorname{Tr}(uX).$$

(iii) *Divergence.* For a field $VG(V)$, $\operatorname{div}=-\sum_a\operatorname{Tr}(E_a\,\partial_aG)$ with $\partial_a$ the derivative along
$V\to Ve^{\varepsilon E_a}$. Here $\delta u=VE$, $\delta u^\dagger=-EV^\dagger$, $\delta G=-EV^\dagger X^\dagger-XVE$, and by (A.1)

$$\operatorname{div}\xi=\sum_a\big[\operatorname{Tr}(E_a^2V^\dagger X^\dagger)+\operatorname{Tr}(E_a^2XV)\big]=-2k\operatorname{Re}\operatorname{Tr}(VX)=2k\operatorname{Re}\operatorname{Tr}X-2k\operatorname{Re}\operatorname{Tr}(uX).$$

(ii) + (iii) $=(4N-2k)\operatorname{Re}\operatorname{Tr}X-2N\operatorname{Re}\operatorname{Tr}(uX)$, the remaining terms of the left side. $\blacksquare$

### A.6 Conclusion

$P_k(X)=\int_{U(k)}dV\,w\,e$ is positive, and conjugation invariant because $dV$ and $w$ are. So $P_k(X)$ is a
function on $\mathcal G_k$, and by (A.6) and Lemma A.3

$$L^\dagger P_k=\int_{U(k)}dV\,w\,e\,T_{\beta(1+V)}=\xi_0\int_{U(k)}\operatorname{div}(w\,e\,\xi)\,dV=0,$$

since $w\,e\,\xi$ is smooth on the compact group $U(k)$ (for $N=k$, $w=1$; for $N>k$, $w$ vanishes where
$u$ is singular). By uniqueness, $P_k\,m_k/\mathcal Z_{N,k}$ is the stationary law, and the law of $X$ is
$P_k\,\mu_k/\mathcal Z_{N,k}$. $\blacksquare$

## Appendix B. Numerical checks

All at $D=\sigma_H^2=1$, $\sigma_A=0$ unless stated. Scripts are in `simulations/`.

### B.1 Sum rule $\Gamma_N$ (§1.2)

BG: Brezin–Gross at $N=\infty$. Gibbs MC: Metropolis on $\pi$ (`bgw_gibbs_mc.py`). SDE: the full $U(N,N)$
simulation (`bottom_exponent.py`). Both at $N=16/32/64$.

| $\Xi$ | BG ($N=\infty$) | Gibbs MC | SDE: $\Gamma_N/N-\tfrac12$ |
|---|---|---|---|
| $0$ | 0 | – | 0.030, 0.017, 0.009 |
| $0.5\,I$ | 0.25 | – | 0.272, 0.259, 0.255 |
| $I$ | 0.75 | 0.752, 0.751, 0.749 | 0.771, 0.757, 0.755 |
| $2\,I$ | 1.75 | – | 1.771, 1.756, 1.755 |
| $2\operatorname{diag}(I_{N/2},0)$ | 0.8214 ($c=0.081$) | 0.822, 0.821, 0.822 | 0.844, 0.830, 0.827 |

The SDE carries an extra $\approx0.5/N$ offset in every row, already visible at $\Xi=0$. It is a
finite-$N$ normalisation of the noise against $\sigma_H^2$, not a failure of the Gibbs law.

### B.2 $\gamma_N$ from simulations (§4)

`bottom_exponent.py`: full spectrum by QR, $dt=0.01$, $T=2000/1500/1000$ at $N=16/32/64$; statistical
error $\pm0.003$–$0.007$. Prediction: $\sqrt{\xi_0(\xi_0-\tfrac12)}$.

| $\xi_0$ | BG phase | predicted | measured $\gamma_N$ | $N\gamma_N$ |
|---|---|---|---|---|
| 0 | strong | 0 | 0.034, 0.018, 0.009 | 0.55, 0.59, 0.57 |
| 0.25 | strong | 0 | 0.035, 0.019, 0.009 | 0.55, 0.61, 0.59 |
| 0.4 | strong | 0 | 0.060, 0.030, 0.021 | 0.96, 0.96, 1.33±0.24 |
| 0.5 | critical | 0 | 0.096, 0.085, 0.067 | 1.5, 2.7, 4.3 |
| 0.55 | weak | 0.1658 | 0.183, 0.182, 0.186 | – |
| 0.6 | weak | 0.2449 | 0.242, 0.251, 0.251 | – |
| 0.75 | weak | 0.4330 | 0.435, 0.440, 0.434 | – |
| 1 | weak | 0.7071 | 0.716, 0.717, 0.710 | – |
| 1.5 | weak | 1.2247 | 1.235, 1.235, 1.228 | – |
| 2 | weak | 1.7321 | 1.745, 1.746, 1.734 | – |
| half-coupled, $\xi=2$ | strong ($c=0.08$) | 0 | 0.035, 0.019, 0.007 | 0.55, 0.60, 0.46 |

* The GWW critical window is $\lvert\xi_0-D/2\rvert\lesssim N^{-2/3}$ ($\approx0.06$ at $N=64$). $\xi_0=0.4$–$0.55$ lie inside
  it. At $\xi_0=0.55$ the measured value sits 0.02 above the prediction and does not move with $N$; this is
  plausibly finite-$N$ rounding of the square-root onset, but it is **not confirmed**. $N\ge128$ would settle it.
* The half-coupled case ($\Xi=2\operatorname{diag}(I_{N/2},0)$) is gapless: a DMPK-like band $[0,\approx0.55]$ from the
  uncoupled channels and a Bragg band $[\approx2.1,\,2.65]$.
* The top exponent $\gamma_1$ matches the main-note formula in all cases ($N=64$: within 0.01).

### B.3 Flag formula and the spectral measure of the bottom vector (§1.3, Appendix C)

`flag_check.py`, $N=32$, $T=400$.

* $\gamma_j-\mathbb E\operatorname{Re}\langle f_j,\Xi Uf_j\rangle$ is independent of $\xi_0$ within noise for $j=1$ and $j=N$, at
  $\xi_0=0,\,0.25,\,0.75,\,1$.
* $\mu_y/\rho$ (weight of $y$ on the eigenphases of $U$ relative to their density; prediction of Appendix C).
  At $\xi_0=0.25$, 8 bins in $\lvert\theta\rvert$: predicted 0.66 0.69 0.77 0.89 1.09 1.36 1.68 1.93, measured
  0.70 0.73 0.80 0.91 1.07 1.31 1.61 1.82. At $\xi_0=1$, 4 bins: predicted 0.84 0.91 1.07 1.40, measured
  0.86 0.92 1.07 1.34.

### B.4 The block law (§2–3) against exact series

These checks are independent of the proof in Appendix A. They use perturbation theory in $\xi_0$ on
polynomial observables, in exact rational arithmetic.

| check | result |
|---|---|
| $k=1$: (2.1) inserted in the stationary PDE of the disk diffusion, symbolic in $N$ (`verify_density.py`) | zero residual through order $t^9$ |
| $k=1$: series of $\langle\operatorname{Re}x\rangle$ (`k1_series.py`, `k1_fit_ratios.py`, `k1_check.py`) | equals the ${}_1F_2$ formula to order $t^{11}$ for $N=2,3,7$ |
| $k=1$, $N\to\infty$ at $t=1$ | 0.7792, 0.7804, 0.7807, 0.78075 for $N=16,64,256,1024$; limit 0.78078 |
| $k=2$: series of $\langle\operatorname{Tr}X\rangle$ from the generator on the five invariants $\operatorname{Tr}X,\operatorname{Tr}X^\dagger,\operatorname{Tr}X^2,\operatorname{Tr}X^{\dagger2},\operatorname{Tr}XX^\dagger$ (`k2_generator.py`, `k2_series.py`) | equals (3.3) as rational functions of $N$ at orders $t^2,t^4,t^6$; $N=3,4,5$ through $t^8$ |
| $k=N=2$ | $\mathcal Z_{2,2}=Z_{\mathrm{BGW}}^2$ through $t^8$ |

The $k=2$, $N=3$ case is $k=N-1$, the one needed for $\gamma_N$. For $k=2$ the partition function was
evaluated through the Schur expansion $\mathcal Z_{N,k}=\sum_{\ell(\kappa)\le k}(Nt)^{2\lvert\kappa\rvert}\langle s_\kappa(H^2)\rangle/([N]_\kappa^3h_\kappa)$, with $\langle\cdot\rangle$ the
average over the Laguerre weight $(\det H)^{2(N-k)}e^{-\operatorname{Tr}H}$ on positive $k\times k$ matrices. This form comes from
an equivalent integral over positive matrices, which is not derived in this note; I have not expanded
(3.1) directly for $k=2$.

### B.5 The formulas of Appendix A

`proof_appendix.py`, at random $X$ and $V$:

| formula | deviation |
|---|---|
| Lemma A.3 for $k=1,\dots,5$, $N\in\{k,k+1,2k+1,3k+2\}$, $\xi_0\in\{0.15,0.8\}$ | relative $2\times10^{-11}$ |
| Lemma A.2 (drift divergence), finite differences on $U(N)\times U(N)$, $(N,k)=(3,1),(4,2),(5,2),(4,4)$ | absolute $2\times10^{-10}$ |
| (A.3) against the $k=2$ generator: $L_0\operatorname{Tr}X$, $L_0\operatorname{Tr}X^2$, $L_0\operatorname{Tr}XX^\dagger$ | equal |

### B.6 The saddle point of §4

`gamma_N_saddle.py`. $\rho^\ast$ is sampled as the spectrum of $WU^\dagger$ with $U$ diagonal at the GWW quantiles and
$W$ a Haar-rotated copy (matrix size 1500; 400 for $t=0.52,\,0.55$). $L$ and the strong-phase $\Phi$ are
evaluated on that spectrum and differentiated in $t$ by finite differences.

| $t=\xi_0/D$ | phase | $\gamma_N/D$ from the saddle | $\sqrt{t(t-\frac12)}$ |
|---|---|---|---|
| 0.20 | strong | −0.007 | 0 |
| 0.30 | strong | −0.008 | 0 |
| 0.40 | strong | −0.000 | 0 |
| 0.52 | weak | 0.1013 | 0.1020 |
| 0.55 | weak | 0.1655 | 0.1658 |
| 0.60 | weak | 0.2447 | 0.2449 |
| 0.75 | weak | 0.4329 | 0.4330 |
| 1.00 | weak | 0.7070 | 0.7071 |
| 1.50 | weak | 1.2247 | 1.2247 |
| 2.00 | weak | 1.7320 | 1.7321 |

* The strong-phase rows scatter by $\pm0.01$ and change sign with the matrix size (size 400 gives
  $-0.004,\,+0.003,\,-0.010$): zero within numerical noise, not to four digits. In those rows
  $c=(1-4t^2)^2/4$ to three digits.
* The identity $L=2\Lambda-\ln2$ holds to $3\times10^{-4}$ at $t=0.6,\,0.75,\,1,\,2$ (size 800).
* The weak-phase rows test only that identity and the closed form of $\Lambda$. The envelope steps of §4
  are algebra and are not tested separately, except through the agreement with B.2 and Appendix C.

### B.7 The bottom formula for general $\Xi$ (§5)

Predictions (5.1), (5.2), (5.4), fixed before the runs.

Two-level $\Xi=\operatorname{diag}(\xi_a\text{ on }N/2\text{ channels},\ \xi_b\text{ on }N/2)$, `two_level.py`; $\pm\approx0.004$:

| $(\xi_a,\xi_b)$ | $\int d\nu_+/\xi$ | predicted $\gamma_N$ | measured, $N=32/64$ |
|---|---|---|---|
| (1, 3) | 0.67 | 0.8515 | 0.865, 0.863 |
| (0.75, 1.5) | 1.00 | 0.5740 | 0.588, 0.579 |
| (0.4, 3) | 1.42 | 0.2255 | 0.230, 0.229 |
| (0.2, 3) | 2.67 | 0 | 0.027, 0.006 ($N\gamma_N=0.9,\,0.4$) |

The (0.4, 3) case is gapped although its weak channels alone ($\xi=0.4<D/2$) would be gapless.
The measured values sit 0.004–0.012 above the prediction. That is the size of the finite-$N$
terms ($\sigma_H^2/(2N)$ and the $O(1/N)$ noise normalisation of these runs); for (1, 3) it does not
shrink between $N=32$ and $64$ within errors.

Weights of $w_N$ on the four eigenspaces $s=+\xi_a,\,-\xi_a,\,+\xi_b,\,-\xi_b$ (`bottom_weights.py`):

| case | measured | predicted |
|---|---|---|
| (1, 3), $N=64$ | 0.839, 0.069, 0.059, 0.033 | 0.839, 0.069, 0.059, 0.033 |
| (0.4, 3), $N=32$ | 0.703, 0.211, 0.046, 0.040 | 0.705, 0.209, 0.046, 0.040 |
| (0.75, 1.5), $N=32$ | 0.700, 0.096, 0.144, 0.061 | 0.702, 0.098, 0.138, 0.062 |

The same runs reproduce the top-vector weights $(D/2)\nu/(a_\ast-s)$ to 0.001.

One weak channel $\xi_o$ in a bulk $\xi=2$ ($g_\ast=1.732$), `bottom_outlier.py`, $N=64$:

| $\xi_o$ | $\gamma_N$ (pred) | $\gamma_{N-1}$ (pred 1.732) | overlap (pred) |
|---|---|---|---|
| 0.5 | 0.508 (0.500) | 1.743 | 0.729 (0.733) |
| 1.0 | 1.005 (1.000) | 1.750 | 0.666 (0.667) |
| 1.4 | 1.399 (1.400) | 1.746 | 0.521 (0.510) |
| 1.9 | 1.730 (1.732) | 1.755 | 0.023 (0) |

Continuous bulk laws (`bottom_bulk.py`, `bottom_bulk_analyse.py`; $N=64$, $T=600$, $D=1$).
$\xi_i$ are the quantiles of the law; $g$ is the root of the discrete-$N$ equation.

| law of $\xi$ | $\int d\nu_+/\xi$ | $g$ | measured $\gamma_N$ | bulk weights, measured / predicted |
|---|---|---|---|---|
| uniform [0.35, 0.8] | 1.84 | 0.1415 | 0.139 | 0.99 – 1.02 |
| semicircle [0.4, 0.9] | 1.60 | 0.2575 | 0.257 | 0.99 – 1.02 |
| uniform [0.45, 1.2] | 1.31 | 0.3711 | 0.380 | 1.00 – 1.01 |
| uniform [0.3, 2] | 1.12 | 0.2953 | 0.305 | 0.99 – 1.10 |
| semicircle [0.6, 1.6] | 0.96 | 0.5974 | 0.606 | 0.99 – 1.02 |
| uniform [1, 3] | 0.55 | 1.0053 | 1.024 | 1.01 – 1.05 |
| semicircle [2, 4] | 0.34 | 2.0481 | 2.061 | 1.01 – 1.07 |
| uniform [0.3, 0.6] | 2.31 | none (gapless) | 0.023 ($N\gamma_N=1.5$) | see below |

"Bulk weights" is the ratio of the measured channel weight $N(p_i^++p_i^-)$ to $(D/2)\,\xi_i/(\xi_i^2-g^2)$,
in six groups of channels, leaving out the two weakest. In the first three rows $g$ is well inside
the gap and $w_N$ is spread over all channels. In the last four gapped rows $g$ is within 0.01–0.02
of $\xi_{\min}$ and the weakest channel carries 0.2–0.5 of the weight; that weight is sensitive to
$1/N$ shifts of $g$, which is where the larger deviations sit.

Local Rayleigh quotients (equipartition, §5) in four groups of channels: 0.255, 0.248, 0.254, 0.258
for semicircle [0.4, 0.9] ($g=0.2575$); 0.370, 0.373, 0.378, 0.385 for uniform [0.45, 1.2] ($g=0.371$).

Strong phase, uniform [0.3, 0.6] ($cD^2=0.057$): the weights are symmetric, $p_i^+\approx p_i^-$. Measured
$N(p_i^++p_i^-)/2$ in eight groups of channels: 0.612 0.595 0.543 0.509 0.474 0.445 0.419 0.403; (5.3):
0.627 0.583 0.543 0.507 0.475 0.447 0.421 0.398; the unregularised $(D/4)/\xi$ would give 0.785 … 0.430.

### B.8 The row vector $\Pi_-^\dagger w_N$ (§6.3, Appendix D.3)

`bottom_green.py`, $N=32$, $T=500$. Two independent trajectories supply $L$ and $L_+=\Sigma L'$. Entries are
$N p^\pm$ averaged over groups of channels (modes $+\xi$, then after the slash modes $-\xi$); predictions
use the $D=1+1/N$ of the simulation.

| law of $\xi$ | (5.2)/(5.3) | $w_N$ | $\Pi_-^\dagger w_N$, normalised |
|---|---|---|---|
| two-level (1, 3) | 1.674, 0.120 / 0.140, 0.067 | 1.674, 0.120 / 0.139, 0.067 | 1.676, 0.120 / 0.138, 0.067 |
| two-level (0.4, 3) | 1.409, 0.093 / 0.418, 0.080 | 1.404, 0.092 / 0.423, 0.081 | 1.414, 0.092 / 0.413, 0.081 |
| $\xi_0=0.75$ | 0.780 / 0.220 | 0.781 / 0.219 | 0.784 / 0.216 |
| uniform [0.45, 1.2] | 1.570, 0.714, 0.468, 0.348 / 0.286, 0.236, 0.202, 0.176 | 1.535, 0.756, 0.472, 0.372 / 0.274, 0.227, 0.195, 0.170 | 1.532, 0.754, 0.475, 0.369 / 0.275, 0.226, 0.197, 0.172 |
| semicircle [0.4, 0.9] | 1.077, 0.724, 0.565, 0.454 / 0.354, 0.307, 0.274, 0.245 | 1.070, 0.721, 0.549, 0.471 / 0.359, 0.308, 0.278, 0.244 | 1.069, 0.718, 0.563, 0.463 / 0.351, 0.311, 0.279, 0.247 |
| uniform [0.3, 0.6] (strong) | 0.598, 0.524, 0.464, 0.414 on both | 0.606, 0.545, 0.488, 0.432 / 0.586, 0.501, 0.445, 0.397 | 0.625, 0.549, 0.486, 0.431 / 0.568, 0.501, 0.443, 0.396 |

* $w_N$ and the normalised $\Pi_-^\dagger w_N$ agree to about 0.01 in every entry.
* The ladder profile is the average weighted by $\lVert\Pi_-^\dagger w_N\rVert^2$. It agrees equally well where that norm is
  bounded (two-level cases, $\xi_0=0.75$, uniform [0.45, 1.2]; mean 1.3–2.3, maximum $\le15$). For
  semicircle [0.4, 0.9] and in the strong phase the norm has a heavy tail at $N=32$ (maximum $5\times10^5$
  and $2\times10^7$, from rare eigenvalues of $U^\dagger U_+$ near 1), and the weighted average is dominated by
  a few samples. So assumption 2 of §6.5 is not tested by these two rows.

### B.9 The $1/N$ coefficient in the strong phase (§5, §6.4)

`kappa_gapless.py`, $T=2\times10^4$, error from 20 blocks. "Predicted" is $1/(2\ell_{\mathrm{eff}})$ from (5.3) with the
$\sigma_H^2=1+1/N$ of the simulation; the last column is its $N=\infty$ value at $\sigma_H^2=1$.

| $\Xi$ | $\sigma_A^2/\sigma_H^2$ | $N=16$: predicted, measured $N\gamma_N$ | $N=32$: predicted, measured | $N=\infty$ |
|---|---|---|---|---|
| $0$ | 0 | 0.531, 0.543 ± 0.027 | 0.516, 0.552 ± 0.027 | 0.500 |
| $0.25\,I$ | 0 | 0.607, 0.619 ± 0.023 | 0.595, 0.569 ± 0.031 | 0.583 |
| $0.35\,I$ | 0 | 0.735, 0.731 ± 0.021 | 0.736, 0.725 ± 0.032 | 0.740 |
| $0.4\,I$ | 0 | 0.879, 0.866 ± 0.029 | 0.905, 0.872 ± 0.027 | 0.944 |
| two-level (0.2, 3) | 0 | – | 0.825, 0.785 ± 0.035 | 0.840 |
| $0$ | 1 | 0.531, 0.536 ± 0.020 | – | 0.500 |
| $0.5\,I$ | 1 | 0.682, 0.702 ± 0.025 | 0.674, 0.720 ± 0.036 | 0.667 |
| $0.8\,I$ | 1 | 1.227, 1.161 ± 0.023 | 1.295, 1.317 ± 0.041 | 1.389 |

* Thirteen of fourteen entries are within 1.4 standard errors; $0.8\,I$ at $N=16$ is 2.9 below (it is the
  case closest to the transition, $\xi_0=D/2=1$).
* The rows with $\sigma_A^2=\sigma_H^2$ test the term $(\sigma_H^2-\sigma_A^2)/2$ of (5.3): with $\sigma_H^2$ in its place the prediction
  for $0.5\,I$ would be 1.18.
* The same runs with $\sigma_A^2=\sigma_H^2$ ($D=2$) in the weak phase, two-level (1, 3): $\gamma_N=0.635,\,0.637$ ± 0.002 at
  $N=16,\,32$, against $g+\sigma_H^2/2N=0.624,\,0.626$ from (5.1). This is the only test of (5.1) with forward
  scattering; the 0.01 excess is the same as in B.7.
* The noise normalisation of each run is calibrated from 100 samples and is itself uncertain by a
  few per cent.

### B.10 The whole spectrum and the crossover (§4.1–4.2)

`crossover.py` ($\Xi=\xi_0I$, $\sigma_A=0$, noise normalised exactly to $D=1$), error of $\gamma_N$ from 20 blocks.
`spectrum_closed_form.py` evaluates (4.1)–(4.3). The predictions were fixed before the runs.

*Whole spectrum.* All $N$ exponents against $\gamma(\kappa_j)$, $\kappa_j=(j-\tfrac12)/N$, in 19 runs
($N=16,32,64,128$; $\xi_0$ from 0.26 to 1.0, both phases). The rms deviation over $j$ is between 0.0012 and
0.0036 in every run; the largest single deviation is 0.013, at $j=N$, $\xi_0=\tfrac12$, $N=16$. Examples
(simulation / (4.2)):

| run | $\kappa=0.02$ | $0.25$ | $0.5$ | $0.75$ | $0.9$ |
|---|---|---|---|---|---|
| $N=128$, $\xi_0=0.4705$ | 1.2585 / 1.2620 | 1.0096 / 1.0104 | 0.7331 / 0.7342 | 0.4392 / 0.4396 | 0.2378 / 0.2359 |
| $N=128$, $\xi_0=0.5$ | 1.2851 / 1.2883 | 1.0359 / 1.0369 | 0.7608 / 0.7612 | 0.4695 / 0.4684 | 0.2713 / 0.2692 |
| $N=64$, $\xi_0=0.5938$ | 1.3694 / 1.3694 | 1.1187 / 1.1188 | 0.8453 / 0.8452 | 0.5609 / 0.5585 | 0.3855 / 0.3831 |
| $N=32$, $\xi_0=1$ | 1.7651 / 1.7644 | 1.4980 / 1.5017 | 1.2357 / 1.2361 | 0.9692 / 0.9663 | 0.8309 / 0.8291 |

`spectrum_saddle.py` solves the saddle numerically, without the closed form; the two agree to all
printed digits (edge, $\sqrt c$, $R$, $\gamma$) for $t=0.25,0.5,1,2$ and $\kappa=0.1,0.5,0.9,0.99$.

*Crossover.* $N^{1/3}\gamma_N$ at $\xi_0=\tfrac12+x\,N^{-2/3}$. In brackets: (4.2) at the last quantile, $N^{1/3}\gamma(1-\tfrac1{2N})$. Last
column: its $N\to\infty$ limit $f_{\mathrm{sc}}(x)$ of (4.3).

| $x$ | $N=16$ | $N=32$ | $N=64$ | $N=128$ | $f_{\mathrm{sc}}$ |
|---|---|---|---|---|---|
| $-1.5$ | 0.087 ± 0.004 [0.094] | 0.074 ± 0.003 [0.074] | 0.065 ± 0.006 [0.062] | – | 0.042 |
| $-0.75$ | 0.136 ± 0.004 [0.133] | 0.121 ± 0.004 [0.114] | 0.109 ± 0.007 [0.102] | 0.108 ± 0.016 [0.094] | 0.082 |
| $0$ | 0.351 ± 0.004 [0.384] | 0.332 ± 0.006 [0.359] | 0.300 ± 0.012 [0.342] | 0.303 ± 0.026 [0.332] | 0.315 |
| $0.75$ | 0.782 ± 0.004 [0.797] | 0.720 ± 0.005 [0.743] | 0.713 ± 0.006 [0.709] | 0.688 ± 0.017 [0.688] | 0.650 |
| $1.5$ | 1.149 ± 0.004 [1.149] | 1.061 ± 0.003 [1.056] | 1.000 ± 0.005 [0.995] | – | 0.886 |

* Away from $x=0$ the finite-$N$ saddle value is within about two standard errors in 11 of 13
  entries (the exceptions are $x=0.75$ at $N=16$ and $32$, 3–5 standard errors low).
* At $x=0$ the measured value is 8–12% below the saddle value at every $N$. This is the expected
  failure of the mean-field estimate inside the window, where the last exponent fluctuates as much
  as its mean.
* The rows drift with $N$ at fixed $x$, so the collapse is not yet reached at $N=128$; corrections to
  scaling are of relative order $N^{-1/3}$. From $N=64,128$: $f(0)\approx0.30\pm0.02$.

### B.11 Energy dependence (§6.6)

`crossover.py` with $S\to S-iE\Sigma$, $\Xi=\xi_0I$, $\sigma_A=0$, $D=1$. `g_of_E` in `spectrum_closed_form.py` evaluates
(6.5)–(6.6). Predictions fixed before the runs: $E_g=0.2251$ for $\xi_0=1$ and $E_g=0.0865$ for $\xi_0=0.75$.

| $\xi_0$ | $E$ | $g$ from (6.6) | $N=16$ | $N=32$ | $N=64$ | linear in $1/N$ from the last two |
|---|---|---|---|---|---|---|
| 1 | 0 | 0.7071 | – | 0.7230 ± 0.0024 | – | – |
| 1 | 0.1 | 0.6689 | 0.7111 ± 0.0026 | 0.6940 ± 0.0027 | 0.6821 ± 0.0023 | 0.670 ± 0.005 |
| 1 | 0.2 | 0.4790 | 0.5690 ± 0.0039 | 0.5332 ± 0.0041 | – | 0.497 ± 0.009 |
| 0.75 | 0.05 | 0.3928 | – | 0.4233 ± 0.0037 | – | – |
| 1 | 0.3 (metal) | – | – | 0.1132 ± 0.0044 | – | – |
| 0.75 | 0.15 (metal) | – | – | 0.0808 ± 0.0028 | – | – |

* At $E=0.1$ the excess over $g$ is $0.042,\,0.025,\,0.013$ at $N=16,32,64$, i.e. $N(\gamma_N-g)=0.68,\,0.80,\,0.85$: an $O(1/N)$
  correction, and the extrapolation agrees with (6.6). At $E=0$ the excess is 0.016.
* At $E=0.2$, close to $E_g$, the excess is larger (0.090, 0.054) and decreases more slowly than $1/N$;
  the two-point extrapolation is 2 standard errors above $g$. The edge is rounded at finite $N$, so
  this point does not test (6.6) sharply.
* Above the predicted edge $\gamma_N$ drops by a factor 5–6 ($N\gamma_N=3.6$ and $2.6$ at $N=32$). There is no
  prediction for these values, and one $N$ does not show that $\gamma_N\propto1/N$ there.
* The $1/N$ coefficient inside the gap grows towards the edge and is not derived.

## Appendix C. An independent large-$N$ closure ($\Xi=\xi_0I$)

This is a second route to the result of §4, found earlier. It also covers the strong phase and gives
the spectral measure of the bottom vector. Level of rigour: as in the main note. Traces
$\tfrac1N\operatorname{Tr}f(U)$ are replaced by their GWW values and $\langle y,f(U)y\rangle$ is treated as self-averaging.

**Spectral measure of the bottom vector.** Let $\mu_y=\sum_a\lvert\langle a\vert y\rangle\rvert^2\delta_{\theta_a}$, with $e^{i\theta_a}$ the
eigenvalues of $U$ and $\vert a\rangle$ its eigenvectors; then $\operatorname{Re}\langle y,\Xi Uy\rangle=\xi_0\int\cos\theta\,d\mu_y$.

* Strong phase ($\xi_0=0.25$): $\mu_y$ is **uniform on the circle**, even though the eigenvalue density
  of $U$ is $\rho=(1+2\xi_0\cos\theta/D)/2\pi$. The measured ratio $\mu_y/\rho$ is $0.70\dots1.82$, against
  $1/(1+0.5\cos\theta)=0.67\dots1.96$ at the bin centres. Hence $\langle y,Uy\rangle\approx0$ (measured 0.0045), and
  $\gamma_N=O(1/N)$.
* Weak phase: $\rho$ has a hole around $\theta=\pi$, so the uniform measure is not available. $\mu_y$ is tilted
  toward the edges of the support but keeps $\int\cos\theta\,d\mu_y>0$, which gives a gap.

**Why uniform: transport cancels selection.** Under the drift, an eigenphase moves with
$v(\theta)=-2\xi_0\sin\theta$. Under $A^{-\dagger}$, $y$'s weight on eigenvector $a$ grows at rate $-2\xi_0\cos\theta_a=v'(\theta_a)$.
So for a weight carried along with its eigenvalue,

$$\partial_t\mu+\partial_\theta(v\mu)=\big(v'-\langle v'\rangle_\mu\big)\mu,$$

and the uniform measure is stationary.

This is the tangent lemma restricted to the eigenvalue directions. It is exactly what the
static-$U$ picture misses: $y$ does go toward $\theta\approx\pi$, but those eigenvalues leave $\pi$ at a rate that
cancels the selection gain.

**Itô equations.** Here $b$ is the unnormalised bottom vector ($b=A^{-\dagger}b_0$, $y=b/\lvert b\rvert$):

$$dU=\big[\xi_0(1-U^2)-DU\big]dt+(dB^\dagger-U\,dB\,U)+(d\beta\,U-U\,d\alpha),$$

$$db=-\big(\xi_0U^\dagger+\tfrac D2\big)b\,dt-(U^\dagger dB^\dagger-d\alpha)\,b .$$

**Resolvents.** $R=(z-U)^{-1}$, $g(z)=\tfrac1N\operatorname{Tr}R$, $G(z)=\langle y,Ry\rangle=\int d\mu_y(\theta)/(z-e^{i\theta})$,
$m=\langle y,Uy\rangle$ (real by the $\theta\to-\theta$ symmetry). Itô's formula for $\langle b,Rb\rangle$ has four groups of terms
(written for $\lvert b\rvert=1$):

| source | contribution |
|---|---|
| drift of $b$ | $-DG-\xi_0\langle y,(U+U^\dagger)Ry\rangle$ |
| $\langle db,R\,db\rangle$ | $+Dg$ |
| $\langle b,dR\,b\rangle$ | $\xi_0\langle y,R(1-U^2)Ry\rangle-D\langle y,RURy\rangle-2D(zg-1)\langle y,RURy\rangle$ |
| cross $\langle db,dR\,b\rangle+{\mathrm{c.c.}}$ | $-D(zg-1)G+Dg\langle y,RUy\rangle$ |

The "mutation" term $Dg$ cancels. After normalising (rate $-2\xi_0m$), the $D$-terms collapse to a
single product:

$$\partial_tG=D(2zg-1)\,\partial_z(zG)+\xi_0\Big[(z^2-1)G'+\big(z-\tfrac1z\big)G-\tfrac mz+2mG\Big].$$

The $\xi_0$ bracket is exactly "transport by $v=-2\xi_0\sin\theta$, plus selection $v'$, minus its mean" (above).
The same computation for $g$ gives the GWW loop equation, with $\lambda=D/\xi_0$ and $u=zg$:

$$\lambda u^2+\big(z-\tfrac1z-\lambda\big)u-(z+W)=0,\qquad W=\tfrac1N\langle\operatorname{Tr}U\rangle .$$

Hence $D(2zg-1)=\xi_0\big[-(z-\tfrac1z)+\sqrt\Delta\big]$, with $\Delta=(z-\tfrac1z-\lambda)^2+4\lambda(z+W)$.

**Stationary equation.** With $H=zG$ (so $H\to1$ at $\infty$) everything combines into

$$\boxed{\ \sqrt\Delta\;H'=\frac mz\,(1-2H)\ }$$

**Strong phase ($\xi_0\le D/2$).** $z\sqrt\Delta=z^2+\lambda z+1=(z-z_0)(z-1/z_0)$, with $z_0<-1$. For
$K=1-2H$ the solution is

$$K\propto\Big[\frac{z-z_0}{z-1/z_0}\Big]^{q},\qquad q=\frac{2m}{1/z_0-z_0}.$$

$G$ must be analytic at $z_0$, which lies outside the unit circle, so $q\in\{0,1,2,\dots\}$. The case $q=1$
gives a non-positive measure ($K$ winds around 0 on the circle, so $\operatorname{Re}K$ changes sign), and
larger $q$ fails the same way or needs $\lvert m\rvert>1$. So $m=0$, $H\equiv1$: **$\mu_y$ is uniform, and $\gamma_N\to0$.**

**Weak phase ($\xi_0>D/2$).** $z\sqrt\Delta=(z+1)\,s(z)$, with $s=\sqrt{(z-e^{i\theta_c})(z-e^{-i\theta_c})}$ and
$\cos(\theta_c/2)=\sqrt{1-D/2\xi_0}=:m_c$. $\mu_y$ is supported on the arc, so $G$ is one analytic function
on $\mathbb C$ minus the arc, with $H(0)=0$. Integrating,

$$K=-\Big[\frac{m_c(1-z)+s}{(1-m_c)(z+1)}\Big]^{m/m_c}.$$

The bracket has a simple zero at $z=-1$, and it changes sign between $\infty$ and $0$. Analyticity at
$z=-1$ together with $K(\infty)=-1$, $K(0)=+1$ forces $m/m_c$ to be an odd positive integer;
$m/m_c=1$ is the solution with a positive density. Therefore

$$\boxed{\ m=\sqrt{1-\frac{D}{2\xi_0}},\qquad\gamma_N\to\sqrt{\xi_0\big(\xi_0-\tfrac D2\big)}\ }$$

$$\mu_y(\theta)\ \propto\ \frac{\sqrt{\sin^2(\theta_c/2)-\sin^2(\theta/2)}}{\cos(\theta/2)}\ \propto\ \frac{\rho_{\mathrm{GWW}}(\theta)}{\cos^2(\theta/2)} .$$

The gap opens as a square root at the GWW transition. For $\xi_0\gg D$ it expands as
$\xi_0-\tfrac D4-\tfrac{D^2}{32\xi_0}$.

**Check on the top exponent.** For $f_1$ only the selection sign flips:

$$\sqrt\Delta\,H'+\Big(2+\frac2{z^2}-\frac{2m}z\Big)H=2-\frac mz .$$

At order $z^{-2}$ this gives $2m^2+\lambda m-2=0$, so $\xi_0m=\sqrt{\xi_0^2+D^2/16}-D/4=a_\ast-D/2$, the exact top
result of the main note in both phases. Numerical check of $\mu_y$: Appendix B.3.

**Missing for a theorem by this route.** The closure (concentration of $\tfrac1N\operatorname{Tr}R$ and $\langle y,Ry\rangle$, exchange
of limits), and uniqueness among positive measures as a lemma.

## Appendix D. Details for §5–6

### D.1 Noise averages and the self-energy

For a $2N\times2N$ matrix $Q$ with $N\times N$ blocks $Q_{ab}$, and $d\mathcal H=\begin{pmatrix}0&dB\\dB^\dagger&0\end{pmatrix}$, $d\mathcal A=\operatorname{diag}(d\alpha,d\beta)$:

$$\mathbb E[d\mathcal H\,Q\,d\mathcal H]=\frac{\sigma_H^2dx}{N}\begin{pmatrix}\operatorname{Tr}Q_{22}&0\\0&\operatorname{Tr}Q_{11}\end{pmatrix},\qquad\mathbb E[d\mathcal A\,Q\,d\mathcal A]=-\frac{\sigma_A^2dx}{N}\begin{pmatrix}\operatorname{Tr}Q_{11}&0\\0&\operatorname{Tr}Q_{22}\end{pmatrix},$$

and the cross terms vanish. Since $d\mathcal H^\dagger=d\mathcal H$ and $d\mathcal A^\dagger=-d\mathcal A$,

$$\mathcal N[\mathcal R]=\frac1N\begin{pmatrix}\sigma_H^2\operatorname{Tr}\mathcal R_{22}+\sigma_A^2\operatorname{Tr}\mathcal R_{11}&0\\0&\sigma_H^2\operatorname{Tr}\mathcal R_{11}+\sigma_A^2\operatorname{Tr}\mathcal R_{22}\end{pmatrix}.$$

*Self-energy.* $\mathcal G(x,x)$, taken as the mean of its two one-sided limits, is $\tfrac12(\Pi_+-\Pi_-)$, which gives the
formula for $\bar S$ in §6.2. For $\bar S=S-\eta\Sigma$: $\bar S^2=\Xi^2+\eta^2=r^2$, so $\Pi_+-\Pi_-=-\bar S/r$, whose diagonal
blocks are $\pm\eta/r$. Both noise terms then add with the same sign,
$\tfrac12\mathbb E[dX(\Pi_+-\Pi_-)dX]/dx=-\tfrac D2\big(\tfrac1N\sum_i\eta/r_i\big)\Sigma$, which is (6.2). An infinitesimal imaginary energy selects the
sign of $\eta$ and makes $\eta=0$ unstable when the second solution exists.

In terms of §1.1: if $L_+$ is the graph of the unitary $U_+$, the upper-left block of $\Pi_+-\Pi_-$ is
$(1+U^\dagger U_+)(1-U^\dagger U_+)^{-1}$. So $\eta\ne0$ means that $U^\dagger U_+$ has eigenvalues at $1$: the two planes are
not transverse in the limit. By the mirror symmetry $x\to-x$, $L_+=\Sigma L'$ in law, with $L'$ an independent
copy of $L$, i.e. $U_+=-U'$.

### D.2 The ladder kernel; Fick's law in the strong phase

Per channel, $\tfrac12(1\mp\bar S/r)$ is a rank-one projector with diagonal entries $\tfrac12(1\pm h)$, $\tfrac12(1\mp h)$, $h=\eta/r$
(upper sign for $z>0$). Write $\mathcal N[\mathcal R]=\operatorname{diag}(n_1,n_2)$, so that $n_1+n_2=Dn/N$ and
$n_1-n_2=-(\sigma_H^2-\sigma_A^2)\,j/N$, with $n=\operatorname{Tr}\mathcal R$, $j=\operatorname{Tr}\Sigma\mathcal R$. For fields $\propto e^{qx}$ the two halves of the
kernel integrate to $(2r+q)^{-1}$ ($z>0$) and $(2r-q)^{-1}$ ($z<0$), and (6.3) becomes

$$n=D\Big\langle\frac{2r}{4r^2-q^2}\Big\rangle n+(\sigma_H^2-\sigma_A^2)\Big\langle\frac{hq}{4r^2-q^2}\Big\rangle j,\qquad j=-D\Big\langle\frac{hq}{4r^2-q^2}\Big\rangle n-(\sigma_H^2-\sigma_A^2)\Big\langle\frac{2rh^2}{4r^2-q^2}\Big\rangle j,$$

with $\langle\cdot\rangle=\tfrac1N\sum_i$. In the weak phase $h=0$, $r=\xi$, and the first equation at $q=2g$ is (5.1). In the
strong phase the first equation at $q=0$ is (6.2), and the second at first order in $q\to\partial_x$ is

$$j\,\Big[1+\tfrac12\eta^2\langle r^{-3}\rangle(\sigma_H^2-\sigma_A^2)\Big]=-\tfrac14\,\eta D\,\langle r^{-3}\rangle\,\partial_xn .$$

At $\Xi=0$: $\eta=r=D/2$, $h=1$, and this is the two-stream equation $\partial_xn=-2\sigma_H^2\,j$ for right and left
movers with backscattering rate $\sigma_H^2$; forward scattering drops out, as it must.

### D.3 From the Green's function to $w_N$: time reversal

*Columns of $\mathcal G$.* By (6.1), for $x\to-\infty$, $\mathcal G(x,0)=-\big(T(0,x)\vert_{L(x)}\big)^{-1}\Pi_-(0)$ has rank one to leading order.
Its columns point along $e(x)\in L(x)$, the direction of $L(x)$ least expanded by $T(0,x)$, i.e. over the
*future* of $x$. So the ladder profile at $x<0$ is $\mathbb E\big[\lVert\cdot\rVert^2\,e\,e^\dagger\big]$. In the coordinates of §1.1,
$e=(y_e,Uy_e)/\sqrt2$ with $y_e$ the lowest right singular vector of $A$ over the future, while $w_N=(y,Uy)/\sqrt2$
with $y$ the lowest left singular vector of $A$ over the *past*.

*Time reversal.* In Stratonovich form $dA\,A^{-1}=\Xi U\,dt+dB\,U+d\alpha$. Split $dB\,U=H+K$ into Hermitian
and anti-Hermitian parts, write $\Xi U=(\Xi U)_h+(\Xi U)_a$ likewise, and $d\beta'=U^\dagger d\beta\,U$. Then by §1.1

$$U^{-1}dU=-2(\Xi U)_a\,dt-2K+d\beta'-d\alpha,\qquad dA\,A^{-1}=\big[(\Xi U)_h\,dt+H\big]+\tfrac12\big(d\alpha+d\beta'\big)-\tfrac12\,U^{-1}dU .$$

The three pieces behave differently under reversal of a stationary path of $U$:

* $(\Xi U)_h\,dt+H$ is Hermitian; $H$ is independent of the noise $K$, $d\beta'-d\alpha$ that drives $U$;
* $\tfrac12(d\alpha+d\beta')$ is anti-Hermitian, independent of $d\beta'-d\alpha$, and symmetric in law;
* $-\tfrac12U^{-1}dU$ is a one-form on the path and changes sign.

$U$ is a reversible diffusion (gradient drift, Gibbs law, §1.2), so the reversed path has the law of
the path. Along it the generator is, in law, the adjoint of the original one, and the factors come in
the opposite order. Hence $A_{\mathrm{reversed}}=A^\dagger$ in law, jointly with the end points of the path. The left
singular vectors of $A_{\mathrm{reversed}}$ at its end point are the right singular vectors of $A$ at its starting
point, so

$$\big(U(x),\,y_e(x)\big)\ \overset{d}{=}\ \big(U(x),\,y(x)\big),$$

and $e$ and $w_N$ have the same weights on $S$. Proposition E.3 is the precise statement, with a proof
that treats the Stratonovich corrections and the dependence of the splitting $H+K$ on $U$.

*The vector $\Pi_-^\dagger w_N$.* The mirror symmetry $x\to-x$ acts as $\Sigma$ and maps $e$ to the column direction $d$
of $\mathcal G(x,0)$ at $x\to+\infty$. From (6.1), $d\propto\Sigma\,\Pi_-^\dagger w_N$, and explicitly

$$\Pi_-^\dagger w_N=\sqrt2\,\big(v,\,-U_+v\big),\qquad v=(1-U^\dagger U_+)^{-1}y .$$

So $\Pi_-^\dagger w_N$, normalised, must have the same weights as $e$ and therefore as $w_N$. This consequence is
what Appendix B.8 tests.

### D.4 The closure identity in the SDE

Write $J=2P_L-1$ (reflection across the Lagrangian plane; $Jw_N=w_N$, $\Sigma J\Sigma=-J$). In
Stratonovich form,

$$dw_N=-J(S\,dt+d\mathcal H)\,w_N+\big(g\,dt+\langle w_N,d\mathcal H\,w_N\rangle\big)w_N+d\mathcal A\,w_N,\qquad dJ=(S\,dt+d\mathcal H)-J(S\,dt+d\mathcal H)J+[d\mathcal A,J].$$

At large $N$ the noise gives the same mutation term as at the top, and for any test function $f$

$$\frac d{dt}\langle w_N,f(S)\,w_N\rangle=-2\operatorname{Re}\langle w_N,f(S)\,JS\,w_N\rangle+(2g-D)\langle w_N,f(S)\,w_N\rangle+D\!\int\!f\,d\nu .$$

The one term that does not close is $\langle w_N,f(S)\,JS\,w_N\rangle$. The weights (5.2) are equivalent to the
stationary identity

$$\operatorname{Re}\big\langle w_N,\,f(S)\,(J-\operatorname{sgn}S)(S-g)\,w_N\big\rangle=-\frac D2\,\langle w_N,f(S)\,w_N\rangle\quad\text{for all }f,$$

i.e. $J$ may be replaced by $\operatorname{sgn}(S)$ at the cost of a shift $D/2$. §6 implies this identity (given
assumption 3) but does not derive it from the SDE. It is not the statement "the plane is frozen at
$U=1$": the diagonal of $J$ in the eigenbasis of $S$ is $\operatorname{sgn}(s)\operatorname{Re}U_{ii}\ne\operatorname{sgn}(s)$, and the off-diagonal part
contributes at the same order. The mean-field replacement $U\Xi U\to\Xi-DU$ (from the stationarity of
$U$) gives the right structure with $D$ in place of $D/2$. For $\Xi=\xi_0I$ the identity follows from
Appendix C.

In the $N$-channel variables, with $a_i=\lvert y_i\rvert^2$, the stationarity of $a_i$ is the exact relation
$\operatorname{Re}\,\bar y_i(U^\dagger\Xi y)_i=g\,a_i-\tfrac D2\big(a_i-\tfrac1N\big)$, while equipartition is the statement $\xi_i\operatorname{Re}\,\bar y_i(Uy)_i=\tfrac g2\big(a_i+\lvert(Uy)_i\rvert^2\big)$.

Two leads for a direct derivation:

* $w_N\propto P_Lu$, where $u$ obeys the linear equation $du=-(S\,dt+dX^\dagger)u$.
* The flag-resolved matrix measure $W^\dagger E_S(ds)W$ in the QR gauge, where
  $dw_j=Sw_j-2\sum_{i<j}w_iH_{ij}-w_jH_{jj}$ with $H=W^\dagger SW$. A kinetic closure of its
  off-diagonal elements would also give the bulk of the Lyapunov spectrum.

### D.5 The top exponent: an exact second moment at every $N$

For the one-sided propagator no diagram selection is needed. $\rho(t)=\mathbb E\big[Tvv^\dagger T^\dagger\big]$ obeys the closed
linear equation (Itô drift plus $\mathcal N$ of D.1)

$$\dot\rho=S\rho+\rho S+(\sigma_H^2-\sigma_A^2)\,\rho+\mathcal N[\rho].$$

For $\rho=f(S)$ one has $\mathcal N[\rho]=\tfrac D{2N}\operatorname{Tr}\rho$, and the growing solution $\rho\propto e^{\Lambda_2t}(a-S)^{-1}$ gives, **exactly at
every $N$**,

$$\tfrac12\Lambda_2:=\lim_{t\to\infty}\frac1{2t}\ln\mathbb E\lVert Tv\rVert^2=\sigma_H^2-\frac D2+a,\qquad\frac1{2N}\sum_{s=\pm\xi_i}\frac1{a-s}=\frac2D,\quad a>\xi_{\max}.$$

(`top_second_moment.py`: agreement to $10^{-10}$ with the top eigenvalue of the full generator, for
$N=3,4$ with and without forward scattering.) As $N\to\infty$, $a\to\max(a_\ast,\xi_1)$, so the phase transition of
the main note is already present in $\Lambda_2$. By Jensen $\gamma_1\le\tfrac12\Lambda_2$: this is a short proof of the upper
bound of the main note at every $N$. The lower bound needs that the growth rate concentrates
($\tfrac12\Lambda_2-\gamma_1\to0$), which is the content of the self-averaging step there. The same remark applies to
the top $k$ exponents with $\Lambda^kT$ in place of $T$.

### D.6 The saddle of §4 for every $\kappa$

*Change of variables.* The saddle density $\rho$ is even in $\varphi$. Let $a=2t\lvert\cos\tfrac\varphi2\rvert$, $s=\sqrt{a^2+c}$, and let $\sigma$ be
the law of $u=(s-\sqrt c)/Y$ on $[0,1]$, $Y=\sqrt{4t^2+c}-\sqrt c$. Three identities:

$$\tfrac12\big(\ln\lvert e^{i\varphi}-e^{i\varphi'}\rvert+\ln\lvert e^{i\varphi}-e^{-i\varphi'}\rvert\big)=\tfrac12\ln\frac{\lvert s^2-s'^2\rvert}{t^2},\qquad\lvert1+e^{i\varphi}\rvert=\frac at,\qquad2\ln a-\ln(s+\sqrt c)=\ln(s-\sqrt c).$$

By the first, the Vandermonde term of $\mathcal S$ is $\tfrac{\kappa^2}2\iint[\ln\lvert s-s'\rvert+\ln(s+s')]$, and its second half cancels the
Brezin–Gross term $-\tfrac{\kappa^2}2\iint\ln(s+s')$. By the other two, the weight and the cross term combine into
$\kappa(1-\kappa)\int\ln(s-\sqrt c)$. Hence

$$\mathcal S=\frac{\kappa^2}2\!\iint\!\sigma\sigma'\ln\lvert u-u'\rvert+\kappa(1-\kappa)\!\int\!\sigma\ln u+2\kappa Y\!\int\!\sigma u+\tfrac12\kappa(2-\kappa)\ln Y+2\sqrt c-\tfrac12(1-\kappa)^2\ln2\sqrt c-c-\tfrac34-\kappa(2-\kappa)\ln t .$$

*Resolvent.* The saddle equation is the one displayed in §4.1. The linear term pushes the gas against
the wall $u=1$ and the logarithm repels it from $u=0$, so the support is $[\omega^2,1]$ and

$$G(z)=\int\frac{\sigma(u)\,du}{z-u}=-\frac1\kappa\Big[\frac{1-\kappa}z+2Y-\sqrt{\frac{z-\omega^2}{z-1}}\,\Big(2Y+\frac Bz\Big)\Big],\qquad B=\frac{1-\kappa}{\omega}=1-Y(1-\omega^2).$$

The first form of $B$ removes the pole at $z=0$; the second is $G\sim1/z$ at infinity.

*The constant $c$.* At fixed $\rho$, $\partial_c\mathcal S=-\big(\tfrac12[\kappa\langle1/s\rangle+(1-\kappa)/\sqrt c]-1\big)^2$, so the stationary point is the Brezin–Gross
condition $\kappa\langle1/s\rangle+(1-\kappa)/\sqrt c=2$. Since $\kappa\langle1/s\rangle=-\tfrac\kappa YG(-\sqrt c/Y)$, the condition reduces to $B=2\sqrt c$. With
$\varepsilon=1-\kappa$:

$$\sqrt c=\frac\varepsilon{2\omega},\qquad Y=\frac{\omega-\varepsilon}{\omega(1-\omega^2)},\qquad4t^2=Y(Y+2\sqrt c)\ \Longrightarrow\ (4.1).$$

*The exponent.* By (3.3), $\tfrac1N\langle\operatorname{Re}\operatorname{Tr}X\rangle=\tfrac1{4t}\,t\partial_tF$, and by the envelope theorem $t\partial_tF$ is the explicit
$t$-derivative of $\mathcal S$ (through $Y$ and $\ln t$). With $\int\sigma u$ read off from $G$ at order $z^{-2}$, and (4.1),

$$\frac1N\langle\operatorname{Re}\operatorname{Tr}X\rangle=t(1-\omega^2)+\frac{(\omega-\varepsilon)^2}{4t(1-\omega^2)}=:R(\omega,\varepsilon).$$

On (4.1), $\partial_\omega R=0$. So $dR/d\kappa=-\partial_\varepsilon R=(\omega-\varepsilon)/\big(2t(1-\omega^2)\big)$ and $\gamma(\kappa)=\sigma_H^2(1-\kappa)+Dt\,dR/d\kappa$ is (4.2).

*Checks.* At $\kappa=1$: $R=1-\tfrac1{4t}$ (weak) and $R=t$ (strong), the GWW values of §1.2. `spectrum_saddle.py`
solves the saddle numerically without the closed form and verifies the Brezin–Gross condition;
`spectrum_closed_form.py` evaluates (4.1)–(4.2).

### D.7 Why non-crossing diagrams dominate

Expand $\mathcal G$ in powers of the disorder around the clean propagator and average with Wick's theorem
(rules and examples: Appendix D.8).
Each contraction of two factors of $dB$ carries $1/N$ and identifies two pairs of channel indices; each
closed index loop gives a factor $N$. A diagram with $p$ contractions and no crossing has $p$ loops and is
$O(1)$; every crossing removes at least one loop and costs $1/N$. The same counting applies to $d\alpha$, $d\beta$
and to the two-line diagrams of the second moment, where the ladder is the planar class. This is the
counting of Wegner's $n$-orbital model (F. Wegner, Phys. Rev. B 19, 783 (1979); cited from memory),
for which the limit is proved. What is not proved here is convergence and uniformity in $x$ for the
two-sided propagator, in particular in the strong phase, where the expansion is not around the
clean $\bar{\mathcal G}$.

### D.8 Feynman rules and sample diagrams

This section spells out the diagrams behind §6.2–6.3. The figures are drawn by
`simulations/draw_diagrams.py`.

**Expansion.** With $\mathcal G_0=(\partial_x-S)^{-1}$, the definition of $\mathcal G$ in §6.1 gives the series

$$\mathcal G=\mathcal G_0+\mathcal G_0\dot X\mathcal G_0+\mathcal G_0\dot X\mathcal G_0\dot X\mathcal G_0+\cdots,\qquad\mathcal G_0(z)=\operatorname{sgn}(z)\,e^{-\lvert S\rvert\lvert z\rvert}E_\mp ,$$

with an integral over the position of every $\dot X$. $\mathcal G_0$ propagates in both directions (forward on $E_-$,
backward on $E_+$), so a path may return to a point it has visited. This is the difference from the
one-sided propagator $\theta(z)e^{Sz}$ of the transfer matrix.

![Feynman rules](figures/diagrams_rules.svg)

**Rules.**

1. A thin line from $x'$ to $x$ is $\mathcal G_0(x-x')$, a $2N\times2N$ matrix. A thick line is $\bar{\mathcal G}$.
2. A dot at $x$ is $\dot X(x)$; integrate over $x$. Matrices are multiplied along the line.
3. Average with Wick's theorem: join the dots in pairs by dashed lines. The noise is white, so a
   dashed line puts its two ends at the same position and removes one integral. With a channel
   index $i$ and a chirality index $a\in\{1,2\}$ (the two blocks),

$$\mathbb E\big[\dot X_{(ai)(bj)}(x)\,\dot X_{(ck)(dl)}(x')\big]=\delta(x-x')\,\frac{\lambda_{ab}}N\,\delta_{il}\,\delta_{jk}\,\delta_{ad}\,\delta_{bc},\qquad\lambda_{ab}=\begin{cases}\ \ \sigma_H^2&a\ne b\\-\sigma_A^2&a=b\end{cases}$$

   For a matrix $Q$ between the two dots this is $\mathbb E[dX\,Q\,dX]/dx$ of Appendix D.1: a multiple of the
   identity in each block, proportional to a block trace of $Q$.
4. Index counting (panel e): a dashed line carries $1/N$, joins the two outer channel indices and
   closes the two inner ones into a loop, which gives $N$ when summed.
5. $\mathcal G_0$ at coinciding points is the mean of its two limits, $\mathcal G_0(0)=\tfrac12(E_--E_+)=-\tfrac12\operatorname{sgn}S$. This is the
   Stratonovich convention.
6. For the second moment, the lower line is $\mathcal G^\dagger$ with dots $\dot X^\dagger$. A dashed line between the two lines
   (a rung) is $\mathcal N[\mathcal R]=\mathbb E[dX\,\mathcal R\,dX^\dagger]/dx$, where $\mathcal R$ is everything between the rung and the source. Both
   noises enter $\mathcal N$ with a plus sign, because $d\mathcal A^\dagger=-d\mathcal A$.

**The mean.**

![Diagrams for the mean](figures/diagrams_mean.svg)

* (a) $=\mathcal G_0\,\Sigma^{(1)}\mathcal G_0$ with $\Sigma^{(1)}=\mathbb E[dX\,\mathcal G_0(0)\,dX]/dx$: one dashed line, one loop, $O(1)$.
* (b) has $\mathcal G_0(x_1-x_2)\,\Sigma^{(1)}\mathcal G_0(x_2-x_1)$ under the outer arc: two dashed lines, two loops, $O(1)$. It exists
  only because $\mathcal G_0$ can return. For the one-sided propagator it vanishes, and (a) alone gives the Itô
  drift.
* (c) is (a) repeated; the Dyson equation in the first row generates it.
* (d) has two dashed lines and one loop: $O(1/N)$.

Summing all diagrams without crossings gives the first row: $\bar{\mathcal G}=\mathcal G_0+\mathcal G_0\,\Sigma\,\bar{\mathcal G}$ with $\Sigma=\mathbb E[dX\,\bar{\mathcal G}(0)\,dX]/dx$.
$\Sigma$ is local and constant, so $\bar{\mathcal G}=(\partial_x-\bar S)^{-1}$ with $\bar S=S+\Sigma$, and $\bar{\mathcal G}(0)=-\tfrac12\operatorname{sgn}\bar S$. This is the equation
for $\bar S$ in §6.2.

*Why the weak phase has $\bar{\mathcal G}=\mathcal G_0$.* $\operatorname{sgn}S$ has no diagonal blocks, and rule 3 only sees block traces.
So $\Sigma^{(1)}=0$, and every diagram of the series vanishes at $E=0$. With a small imaginary energy,
$S\to S-\epsilon\Sigma$, the diagonal blocks of $\mathcal G_0(0)$ are $\pm\epsilon/2\xi_i$ and each nesting as in (b) multiplies the
result by $\tfrac D2\cdot\tfrac1N\sum_i1/\xi_i$:

$$\eta=\epsilon\Big[1+\frac D2\Big\langle\frac1\xi\Big\rangle+\Big(\frac D2\Big\langle\frac1\xi\Big\rangle\Big)^2+\cdots\Big]=\frac{\epsilon}{1-\tfrac D2\langle1/\xi\rangle}.$$

The series converges iff $\int d\nu_+/\xi<2/D$, the weak-phase condition. Beyond it the response to $\epsilon$ is
infinite and $\eta$ stays finite as $\epsilon\to0$: the solution $\eta\ne0$ of (6.2). It is not reached at any finite
order.

**The second moment.**

![Ladder diagrams](figures/diagrams_ladder.svg)

The first row is (6.3). The lines are thick: every diagram of the mean is already summed on each
line. In the weak phase, by Appendix D.1 a rung replaces $\mathcal R(x')$ by $\tfrac D{2N}\,n(x')$ times the identity
($n=\operatorname{Tr}\mathcal R$; the current $j$ is not generated), and the two lines leaving the rung give
$\operatorname{Tr}\bar{\mathcal G}(z)\bar{\mathcal G}(z)^\dagger=\sum_ie^{-2\xi_i\lvert z\rvert}$. So with $K(z)=\tfrac D2\cdot\tfrac1N\sum_ie^{-2\xi_i\lvert z\rvert}$ the three terms drawn are

$$n=n_0+K\ast n_0+K\ast K\ast n_0+\cdots,$$

a geometric series in the convolution with $K$. On $e^{-2g\lvert x\rvert}$ the kernel acts as $\hat K(g)=\tfrac D2\int d\nu_+\,\xi/(\xi^2-g^2)$, and
the series has its pole at $\hat K(g)=1$, which is (5.1). Each rung has one dashed line and one loop,
so every term is $O(1)$.

Diagram (b) is the simplest crossed one. It needs one line to visit $x'$ before $x''$ and the other
line the opposite order, which the two-sided propagator allows. It has two dashed lines and no
index loop: $O(1/N)$ relative to the two-rung ladder.

**What is kept.** All diagrams that can be drawn without crossing dashed lines, with the two
propagator lines of the second moment drawn as the two sides of a strip. Appendix D.7 gives the
counting for a general diagram.

## Appendix E. The assumptions of §6.5: what can be proved

Assumptions 2 and 3 of §6.5 both say that an average weighted by the squared norm of the Green's
function equals the unweighted one. This appendix proves two exact statements, valid for every $N$,
$\Xi$ and $\sigma_A$, which give one half of assumption 2 and the time-reversal step of assumption 3. What
remains of both is a single statement about fluctuations, (E.4), which is tested numerically (E.5).

**Physical picture.** $\lVert\mathcal G(x,0)\rVert^2$ is the intensity at $x$ of a wave injected at $0$ at an energy inside
the gap of the clean wire: an evanescent wave. The ladder of §6.3 computes the intensity averaged
over disorder, $n(x)$. The exponent $\gamma_N$ is the decay rate of the intensity in one typical sample. The
two differ in general, because the average is dominated by rare samples in which the wave decays
unusually slowly; this is the difference between $\langle T\rangle$ and $e^{\langle\ln T\rangle}$ of one-dimensional localization.
Assumption 2 says that with $N$ channels the difference disappears in the insulating phase: the
evanescent mode is spread over all channels and each sample averages itself. Assumption 3 says the
same for the shape of the mode: its distribution over the channels in a typical sample is the
one of the averaged intensity.

Notation: $y=f_N$, $w_N=(y,Uy)/\sqrt2$, and

$$\varphi:=\langle w_N,S\,w_N\rangle=\operatorname{Re}\langle y,\Xi Uy\rangle,\qquad\mu:=\frac{\sigma_H^2}{2N},\qquad\lvert\varphi\rvert\le\lVert\Xi\rVert .$$

$A=A(x)$ is the matrix of §1.1 over $[0,x]$, $A(0)=1$, and $A(x)Q_0=Q(x)R(x)$ is its QR decomposition for a
fixed unitary $Q_0$ with last column $q_0$. Then $R^{-1}Q^\dagger=Q_0^\dagger A^{-1}$, and its last row gives

$$R_{NN}(x)^{-1}=\lVert A(x)^{-\dagger}q_0\rVert,\qquad y(x)=\frac{A(x)^{-\dagger}q_0}{\lVert A(x)^{-\dagger}q_0\rVert}.\tag{E.1}$$

So $R_{NN}^{-2}$ is quadratic in $A^{-1}$: it is an intensity, a second moment of the kind the ladder computes.
$\varphi$ is the local mass seen by the bottom mode: the expectation of the mass matrix $S$ in the mode, which
is $+\xi_i$ on one of the two modes of channel $i$ and $-\xi_i$ on the other.

### E.1 The growth of the bottom vector

**Proposition E.1.** For every $N$, $\Xi$, $\sigma_A$ and every initial condition $(U(0),q_0)$,

$$\ln R_{NN}(x)=\mu x+\int_0^x\varphi\,dt+M_x ,$$

where $M$ is a Brownian motion with $\mathbb E M_x^2=\mu x$, **independent of the path of $(U,y)$**. Consequently,
for every real $q$,

$$\mathbb E\,R_{NN}(x)^{-q}=e^{q(q-2)\mu x/2}\ \mathbb E\exp\Big(-q\int_0^x\varphi\,dt\Big),\qquad\text{in particular}\qquad\mathbb E\,\lVert A^{-\dagger}q_0\rVert^2=\mathbb E\,e^{-2\int_0^x\varphi\,dt}.\tag{E.2}$$

*Proof.* In Itô form for both noises, §1.1 reads $dA\,A^{-1}=\big[\tfrac12(\sigma_H^2-\sigma_A^2)+\Xi U\big]dt+dG+d\alpha$, where $G=\int dB\,U$
is a Ginibre Brownian motion ($\mathbb E\lvert dG_{ij}\rvert^2=\sigma_H^2dt/N$). With $(dG+d\alpha)^2=-\sigma_A^2dt$, the vector $a=A^{-\dagger}q_0$ obeys
$da=-\big[\tfrac12D+U^\dagger\Xi^\dagger\big]a\,dt-(dG^\dagger-d\alpha)\,a$. Using $dG\,dG^\dagger=\sigma_H^2dt$, $d\alpha\,d\alpha^\dagger=\sigma_A^2dt$ and $\langle y,d\alpha\,y\rangle\in i\mathbb R$,

$$\frac{d\lVert a\rVert^2}{\lVert a\rVert^2}=-2\varphi\,dt-2\,dM,\qquad dM:=\langle y,dH\,y\rangle,\qquad H:=\tfrac12(G+G^\dagger),\qquad d\langle M\rangle=\mu\,dt .$$

So $d\ln\lVert a\rVert=-(\mu+\varphi)dt-dM$, which is the first claim with (E.1), and $M$ is a Brownian motion by
Lévy's theorem.

*Independence.* $U$ is driven by $K=\tfrac12(G-G^\dagger)$, $\alpha$, $\beta$ (§1.1), and $H$ is independent of them. The direction
$y$ is driven by $(1-yy^\dagger)\,da$, in which $H$ enters only through $(1-yy^\dagger)\,dH\,y$. Fix $\theta\in\mathbb R$ and let
$d\mathbb P^\theta=\exp(\theta M_x-\tfrac12\theta^2\mu x)\,d\mathbb P$. Since $d\langle H_{ij},M\rangle=\mu\,y_i\bar y_j\,dt$, under $\mathbb P^\theta$ the process $\tilde H=H-\theta\mu\int yy^\dagger dt$ has the
law of $H$, and $K,\alpha,\beta$ are unchanged (Girsanov). Replacing $dH$ by $d\tilde H+\theta\mu\,yy^\dagger dt$ in the equations of
$(U,y)$ changes nothing, because $(1-yy^\dagger)\,yy^\dagger y=0$. So $(U,y)$ solves the same equation under $\mathbb P^\theta$ and $\mathbb P$,
and by uniqueness in law its path has the same law under both. Hence for every bounded functional
$\Phi$ of the path, $\mathbb E\big[e^{\theta M_x}\Phi\big]=e^{\theta^2\mu x/2}\,\mathbb E[\Phi]$: $M_x$ is Gaussian and independent of the path. (E.2)
follows from $R_{NN}^{-q}=e^{-q\mu x}e^{-q\int\varphi}e^{-qM_x}$. $\qquad\blacksquare$

*Physical meaning.* The log-amplitude of the bottom mode is a biased random walk with three
terms. $\varphi$ is the local evanescent decay rate set by the mass. $M$ is backscattering of the mode into
itself: the diagonal element $\langle y,dH\,y\rangle$ rescales the amplitude and cannot change the shape of the mode
or the reflection matrix, which is why it is independent of both. $\mu$ is the DMPK term, the bias that
this random walk acquires because the mode is the last of $N$.

For the intensity ($q=2$) the walk and its bias cancel exactly in the average: $\mathbb E\,e^{-2\mu x-2M_x}=1$. So

* the *averaged* intensity decays only through the mass, at the rate $-\Lambda(-2)$ of (E.2). At $\Xi=0$ it
  does not decay at all, at any $N$: this is flux conservation, the massless diffuson of §6.4;
* the *typical* intensity decays at $2\gamma_N=2\mu+2\,\mathbb E\varphi$. The term $2\mu$ is pure fluctuation: it is the whole
  localization length of the massless wire, $\xi_{\mathrm{loc}}=2N\ell$.

*Remarks.*
* The same argument applies to every $j$, with $y\to f_j$ and drift $\sigma_H^2(2N-2j+1)/2N$: the $M_j=\int\langle f_j,dH\,f_j\rangle$
  are independent Brownian motions, independent of the path of $U$ and of the flag. (Only $j=N$ is
  checked numerically here.)
* At $\Xi=0$, $\varphi=0$: the $\ln R_{jj}$ are exactly independent Gaussians with mean and variance given by
  DMPK, at every $N$ and $x$, and $\mathbb E R_{NN}^{-2}=1$.
* The variance of the finite-length exponent is exactly $\operatorname{Var}\ln R_{NN}(x)=\mu x+\operatorname{Var}\int_0^x\varphi\,dt$.

### E.2 Assumption 2: second moment against $\gamma_N$

Let $\Lambda(\theta)=\lim_{x\to\infty}\tfrac1x\ln\mathbb E\exp\big(\theta\int_0^x\varphi\,dt\big)$. It is convex, $\Lambda(0)=0$, and $\Lambda'(0)=\mathbb E_\pi\varphi=\gamma_N-\mu$ (§1.3). I assume
that the limit exists and is twice differentiable on $[-2,0]$ at fixed $N$ (it is the principal
eigenvalue of the generator of $(U,y)$ plus $\theta\varphi$). By (E.2) the second moment decays at the rate
$2g_2:=-\Lambda(-2)$.

**Corollary E.2 (one half of assumption 2).** For every $N$,

$$\gamma_N\ \ge\ \frac{\sigma_H^2}{2N}+g_2\ \ge\ \frac{\sigma_H^2}{2N}+g_n ,$$

where $2g_n$ is the decay rate of $n(x)=\operatorname{Tr}\mathcal R(x)$ in §6.3 (source $\rho=1$).

*Physical meaning.* The typical intensity decays at least as fast as the averaged one, and the
difference is at least the DMPK term. The ladder therefore gives a lower bound on $\gamma_N$.

*Proof.* The first inequality is Jensen, $\Lambda(-2)\ge-2\Lambda'(0)$. For the second, write $\Pi_-v=(Cv,\,UCv)$. The
orthogonal projector on $L$ is of this form with $C_0C_0^\dagger=\tfrac12$, and $\Pi_-\Pi_-^\dagger\ge P_L$ for any projector on $L$, so
$CC^\dagger\ge\tfrac12$. Since $T(x,0)$ maps $(y,U(0)y)$ to $(A^{-1}y,\,U(x)A^{-1}y)$ for $x<0$ ($A$ over $[x,0]$),

$$n(x)=\mathbb E\operatorname{Tr}\big[T\,\Pi_-\Pi_-^\dagger T^\dagger\big]=2\,\mathbb E\operatorname{Tr}\big[A^{-1}CC^\dagger A^{-\dagger}\big]\ \ge\ \mathbb E\operatorname{Tr}\big[A^{-1}A^{-\dagger}\big]=N\,\mathbb E_{q_0}\lVert A^{-\dagger}q_0\rVert^2 ,$$

with $q_0$ uniform on the sphere. So $n$ decays no faster than the second moment in (E.2). $\qquad\blacksquare$

With assumption 1 ($g_n\to g$) this gives $\liminf\gamma_N\ge g$, and it explains the offset $g+\sigma_H^2/2N$ used in the
comparisons of Appendix B.

**The other half.** Taylor's formula for $\Lambda$ gives the exact difference

$$\gamma_N-\frac{\sigma_H^2}{2N}-g_2=\frac12\int_{-2}^0(2+\theta)\,\Lambda''(\theta)\,d\theta\ \le\ \sup_{[-2,0]}\Lambda'' ,\tag{E.3}$$

where $\Lambda''(\theta)\ge0$ is the variance per unit length of $\int\varphi\,dt$ in the process tilted by $e^{\theta\int\varphi}$. At $\theta=0$ it is

$$\sigma_\varphi^2:=\lim_{x\to\infty}\frac1x\operatorname{Var}\int_0^x\varphi\,dt=2\int_0^\infty\operatorname{Cov}_\pi\big(\varphi(0),\varphi(t)\big)\,dt .$$

So assumption 2 is equivalent to

$$\int_{-2}^0(2+\theta)\,\Lambda''(\theta)\,d\theta\ \longrightarrow\ 0\qquad(N\to\infty),\tag{E.4}$$

for which $\sup_{[-2,0]}\Lambda''\to0$ suffices: the local mass $\varphi$ seen by the mode, averaged along the wire, must
not fluctuate from sample to sample. If it did, the averaged intensity would be carried by rare
stretches of wire where the mode sees a smaller mass (as in a Lifshitz tail), and the ladder would
underestimate $\gamma_N$. This is **not proved**. $\varphi$ is a sum over the $2N$ modes of $S$ with weights of order $1/N$
(5.2), so $\sigma_\varphi^2=O(1/N)$ is what one expects, and it is what the simulations show (E.5).

### E.3 Assumption 3: time reversal

**Proposition E.3.** Let $U$ be stationary on $[0,x]$. Then

$$\big(U(0),\,U(x),\,A\big)\ \overset{d}{=}\ \big(U(x),\,U(0),\,A^\dagger\big).$$

*Physical meaning.* This is reciprocity. A sample read from right to left is an equally likely
sample, because the reflection matrix is a reversible process, and the wave operator of the
mirrored sample is the adjoint. So the pattern over the channels at the detector, for a source far
away, has the same statistics as the pattern at the source, for a detector far away. The first is
the mode $w_N$, built up from the past. The second is what the last rung of the ladder describes.

*Proof.* In Stratonovich form (§1.1; $G$, $\alpha$, $\beta'=\int U^\dagger d\beta\,U$ are Brownian motions and $H$, $K$ are as in E.1)

$$dA\,A^{-1}=\underbrace{\big[\tfrac12\sigma_H^2+(\Xi U)_h\big]dt+dH}_{\text{Hermitian}}+\underbrace{\tfrac12\,d(\alpha+\beta')}_{\text{anti-Hermitian}}-\tfrac12\,U^{-1}\!\circ dU,\qquad U^{-1}\!\circ dU=-2(\Xi U)_a\,dt-2\,dK+d(\beta'-\alpha).$$

(i) $(G,\alpha,\beta')$ is a Brownian motion with deterministic covariances, so $H$, $K$, $\alpha+\beta'$, $\beta'-\alpha$ are
independent. $U$ is a strong solution driven by $(K,\beta'-\alpha)$. Hence $\mathcal N:=H+\tfrac12(\alpha+\beta')$ is independent of the
path of $U$.

(ii) $U$ is a gradient diffusion with isotropic noise (§1.1–1.2), hence reversible: $\hat U(t)=U(x-t)$ has the
law of $U$.

(iii) $A(x)$ is the limit of the symmetric products $\prod_ie^{\Delta_i}$ (later factors on the left), with

$$\Delta_i=\big[\tfrac12\sigma_H^2+(\Xi\bar U_i)_h\big]\Delta t+\Delta_i\mathcal N-\tfrac12\ln\big(U_i^{-1}U_{i+1}\big),\qquad\bar U_i\ \text{the midpoint}.$$

Then $A(x)^\dagger=\prod_ie^{\Delta_i^\dagger}$ with the *earlier* factors on the left, and
$\Delta_i^\dagger=\big[\tfrac12\sigma_H^2+(\Xi\bar U_i)_h\big]\Delta t+(\Delta_i\mathcal N)^\dagger-\tfrac12\ln\big(U_{i+1}^{-1}U_i\big)$. This is the same product for the reversed path $\hat U$
and the noise $\hat{\mathcal N}$ with increments $(\Delta_i\mathcal N)^\dagger$ in reversed order. $\hat{\mathcal N}$ has the law of $\mathcal N$ (the adjoint flips the
sign of the anti-Hermitian part) and is independent of $\hat U$. With (ii), $(\hat U,\hat{\mathcal N})$ has the law of $(U,\mathcal N)$,
which is the claim. $\qquad\blacksquare$

The only step not written out is the convergence of the symmetric products in (iii) to the
Stratonovich solution, which is standard.

**Corollary E.4.** For every $x$, $N$ and every matrix function $Q(U)$,

$$\mathbb E\operatorname{Tr}\big[A^{-1}\,Q(U(x))\,A^{-\dagger}\big]=\mathbb E\operatorname{Tr}\big[A^{-\dagger}\,Q(U(0))\,A^{-1}\big].$$

The left side is $N\,\mathbb E\big[R_{NN}^{-2}\,\langle y,Q(U)y\rangle\big]$ by (E.1), with $q_0$ uniform: the profile of $w_N$ weighted by the
second moment. The right side is the profile of the columns of $A^{-1}$ at the far end, which is
what the ladder of §6.3 computes at $x\to-\infty$ (the factor $CC^\dagger$ at the other end changes only the
normalisation, if the tilted generator has a spectral gap). So

$$\text{ladder weights }(5.2)\ =\ \text{weights of }w_N\text{ in the average weighted by }R_{NN}^{-2} ,$$

exactly, and the time-reversal step of Appendix D.3 is proved. What remains of assumption 3 is to
remove the weight $R_{NN}^{-2}=e^{-2\int\varphi}\times$(independent factor): the same kind of statement as (E.4), for
the covariance of $\int\varphi\,dt$ with the weights of $w_N$.

*Consistency.* By E.1, $\tfrac d{dx}\mathbb E\lVert a\rVert^2=-2\,\mathbb E\big[\lVert a\rVert^2\varphi\big]$, so $g_2$ is the weighted mean of $\varphi=\int s\,\langle w_N,E_S(ds)w_N\rangle$. With
the weights (5.2) this is $\int s\,M_N(ds)=g\cdot\tfrac D2\int d\nu_+\,\xi/(\xi^2-g^2)=g$ by (5.1). So the value of the rate and the
weights are tied by the exact flag formula: if (5.2) holds for the unweighted law of $w_N$, then
$\gamma_N=\mu+g$ follows from §1.3 without assumption 2.

### E.4 Assumption 4

Not proved. Two things can be said.

* For $\Xi=\xi_0I$ assumption 4 is not needed: (5.3) is the slope of the closed-form saddle (§4.1).
* By E.1, $\gamma_N=\sigma_H^2/2N+\mathbb E_\pi\varphi$ exactly, and (5.3) is equivalent to

$$N\,\mathbb E_\pi\varphi\ \to\ \frac D2\Big[\frac1{c\,\langle s^{-3}\rangle}-\frac12\Big],$$

  a function of $D$ and $\Xi$ only. So the term of (5.3) that distinguishes $\sigma_H$ from $\sigma_A$ is the exact term
  $\sigma_H^2/2N$, and assumption 4 is needed only for the part that depends on $D$.
* DMPK universality for class A says that the bottom exponent of a diffusive wire has variance
  per unit length equal to its mean (single-parameter scaling). With the last remark of E.1 this reads $\sigma_\varphi^2=\mathbb E_\pi\varphi$ at order $1/N$
  in the strong phase, which is a test of that half of assumption 4 (E.5).

### E.5 Numerical checks

*E.1 and E.3* (`exact_identities.py`: $N=3$, $\Xi=\operatorname{diag}(0.4,1,2)$, $\sigma_H^2=1$, $\sigma_A^2=\tfrac12$, $8\times10^4$ windows of length
$x=1$ from the stationary state, step $0.01$; errors from 20 blocks).

| quantity | measured | exact statement |
|---|---|---|
| $\mathbb E M_x$ | −0.0017 ± 0.0018 | 0 |
| $\operatorname{Var}M_x/x$ | 0.1646 ± 0.0009 | $\mu=0.1667$ |
| $\operatorname{Cov}(M_x,\int\varphi)$ | 0.0005 ± 0.0003 | 0 ($\operatorname{Var}\int\varphi=0.071$) |
| $\mathbb E R_{NN}^{-1}$ against (E.2) | 0.7556 ± 0.0018 | 0.7548 ± 0.0014 |
| $\mathbb E R_{NN}^{-2}$ against (E.2) | 0.7288 ± 0.0044 | 0.7284 ± 0.0030 |
| $\mathbb E R_{NN}^{-3}$ against (E.2) | 0.906 ± 0.015 | 0.906 ± 0.006 |
| $\mathbb E\operatorname{Tr}[A^{-1}Q(U(x))A^{-\dagger}]$ against $\mathbb E\operatorname{Tr}[A^{-\dagger}Q(U(0))A^{-1}]$ | 0.2453 ± 0.0042 | 0.2451 ± 0.0039 (difference 0.0003 ± 0.0029) |
| control: $\mathbb E\operatorname{Tr}[A^{-1}Q(U(0))A^{-\dagger}]$ | 0.5128 ± 0.0031 | differs, as it should |
| $\mathbb E\operatorname{Tr}[A^\dagger AQ(U(x))]$ against $\mathbb E\operatorname{Tr}[AA^\dagger Q(U(0))]$ | 246.2 ± 0.7 | 246.4 ± 0.8 (control: 279.3 ± 0.8) |

$Q(U)=(\Xi U)_h$. The variance of $M$ is 1.2% low (2.3 standard errors), which is a step-size effect: with step
$0.0025$ it is $0.1659\pm0.0010$.

*Fluctuations of $\varphi$* (`phi_variance.py`: $\sigma_H^2=D=1$, $\sigma_A=0$, noise normalised exactly; $T=8000$ for $N\le16$,
$6000$ for $N=32$, $3000$ for $N=64$; $\sigma_\varphi^2$ from the variance of means over blocks of length 20, error from the
$\chi^2$ law of a variance).

| $\Xi$ | $N$ | $\sigma_\varphi^2$ | $N\sigma_\varphi^2$ | variance rate of the exponent | $\mu+\sigma_\varphi^2$ |
|---|---|---|---|---|---|
| $I$ (weak) | 8 | 0.0100 ± 0.0007 | 0.080 | 0.069 ± 0.005 | 0.073 |
| | 16 | 0.0045 ± 0.0003 | 0.072 | 0.033 ± 0.002 | 0.036 |
| | 32 | 0.0019 ± 0.0002 | 0.061 | 0.019 ± 0.002 | 0.018 |
| | 64 | 0.0010 ± 0.0001 | 0.061 | 0.008 ± 0.001 | 0.009 |
| two-level (1, 3) (weak) | 16 | 0.0029 ± 0.0002 | 0.047 | 0.032 ± 0.002 | 0.034 |
| | 32 | 0.0018 ± 0.0001 | 0.056 | 0.016 ± 0.001 | 0.017 |
| $0.25\,I$ (strong) | 8 | 0.0101 ± 0.0007 | 0.081 | 0.074 ± 0.005 | 0.073 |
| | 16 | 0.0052 ± 0.0004 | 0.083 | 0.039 ± 0.003 | 0.036 |
| | 32 | 0.0026 ± 0.0002 | 0.082 | 0.017 ± 0.001 | 0.018 |
| | 64 | 0.0012 ± 0.0001 | 0.077 | 0.009 ± 0.001 | 0.009 |

* $\sigma_\varphi^2=O(1/N)$ in all three cases, which is (E.4) at $\theta=0$. $\Lambda''$ at $\theta\ne0$ was not measured.
* *Weak phase, $\Xi=I$.* If $\Lambda''$ is constant on $[-2,0]$, (E.3) reads $\gamma_N-\mu-g_2=\sigma_\varphi^2$. The left side is known
  independently of §6: the exact formula (4.2) at the last quantile gives $N(\gamma_N-\mu-g)=0.0596,\,0.0610,\,0.0617,\,0.0621$
  at $N=8,16,32,64$ (limit $\tfrac1{16}$). The measured $N\sigma_\varphi^2$ is $0.061\pm0.005$ at $N=32$ and $0.061\pm0.007$ at $N=64$. So for
  uniform coupling the $1/N$ difference between the typical and the averaged decay is the
  fluctuation of the local mass, as (E.3) says.
* *Strong phase.* DMPK universality (E.4) predicts $N\sigma_\varphi^2=N\,\mathbb E_\pi\varphi\to Dt^2/(1-4t^2)=0.0833$ at $t=0.25$. Measured:
  $0.081,\,0.083,\,0.082,\,0.077$, each with an error of 7–12%. Variance equal to mean also gives $g_2\approx0$ in
  (E.3): the averaged intensity does not decay, as for the massless diffuson.
* The last two columns test the last remark of E.1; they agree within 1.5 standard errors.
* With blocks of length 80 the estimates of $\sigma_\varphi^2$ agree within errors, except at $N=64$ (37 blocks only),
  where they scatter by a factor 2 in both directions.

