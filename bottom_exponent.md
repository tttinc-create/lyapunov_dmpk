# The bottom exponent $\gamma_N$ in coherent DMPK

*Companion to `dmpk_lyapunov_phase_transition.md`. Unitary class A, notation as there:*

$$dT=(S\,dt+\circ d\mathcal H+\circ d\mathcal A)\,T\ \text{ on } U(N,N),\qquad S=\begin{pmatrix}0&\Xi\\ \Xi^\dagger&0\end{pmatrix},\qquad D=\sigma_H^2+\sigma_A^2,\qquad \sigma_H^2=1/\ell .$$

The smallest positive exponent $\gamma_N$ controls transport: $\langle\ln g\rangle\approx-2\gamma_NL$ at long distance, so
$\xi_{\mathrm{loc}}=1/\gamma_N$. The top-exponent theory of the main note follows a $k$-plane with $k$ fixed as
$N\to\infty$ and says nothing at $k=N$.

**Route of the derivation.**

1. The $N$ growing directions span a Lagrangian plane, the graph of a unitary $U$. $U$ has an exact Gibbs
   (Brezin–Gross–Witten) stationary law. This gives the sum $\Gamma_N=\sum_j\gamma_j$ (§1–2).
2. Individual exponents need the flag inside the plane: $\gamma_j=$ DMPK ladder $+\ \mathbb E\operatorname{Re}\langle f_j,\Xi Uf_j\rangle$ (§6).
3. For $\Xi=\xi_0I$ the $k\times k$ block $X=F_k^\dagger UF_k$ is a closed diffusion (§8). Its stationary law is
   an explicit integral over $U(k)$ (§9, proof in Appendix A). This gives every $\gamma_k$ at every $N$.
4. The large-$N$ saddle point of that formula gives $\gamma_N\to\sqrt{\xi_0(\xi_0-D/2)}$ (§10). An independent
   large-$N$ closure gives the same (§7).
5. General $\Xi$: §11–12.

Math is written with `$…$` and `$$…$$` (renders in the VS Code preview, GitHub and pandoc).

## 0. Summary

| statement | status |
|---|---|
| The reflection matrix $U$ of the semi-infinite guide has stationary law $\pi(U)\propto\exp\big(\tfrac{2N}{D}\operatorname{Re}\operatorname{Tr}\Xi U\big)$, at every $N$ (§1). | exact |
| $\Gamma_N=\sigma_H^2N/2+\langle\operatorname{Re}\operatorname{Tr}\Xi U\rangle_\pi$ (§2). | exact; large $N$ from Brezin–Gross |
| $\gamma_j=\sigma_H^2\tfrac{2N-2j+1}{2N}+\mathbb E\operatorname{Re}\langle f_j,\Xi Uf_j\rangle$; $2\gamma_N$ is the synchronisation rate of $U$ (§6). | exact |
| $\Xi=\xi_0I$: the $k\times k$ block has stationary density $P_k(X)=\int_{U(k)}dV\,\lvert\det(1+V)\rvert^{2(N-k)}e^{2Nt\operatorname{Re}\operatorname{Tr}[(1+V)X]}$, $t=\xi_0/D$ (§9). | proved (Appendix A); each step also checked numerically |
| Hence $\Gamma_k=\sigma_H^2k(1-\tfrac{k}{2N})+\tfrac{D}{4N}\,t\partial_t\ln\mathcal Z_{N,k}$, with $\mathcal Z_{N,1}={}_1F_2(N-\tfrac12;N,N;4N^2t^2)$ and $\mathcal Z_{N,N}=Z_{\mathrm{BGW}}^2$ (§9). | exact |
| $\Xi=\xi_0I$: $\gamma_N\to\sqrt{\xi_0(\xi_0-D/2)}$ for $\xi_0>D/2$, and $0$ below. | weak phase: derived from the exact formula by a saddle point (§10), and independently by a closure (§7). Strong phase: closure (§7); saddle only numerically. Simulations agree to $\approx1\%$ (§3) |
| General $\Xi$: $\gamma_N\to g$ with $\int d\nu_+\,\xi/(\xi^2-g^2)=2/D$; weights $(D/2)\nu/(\lvert s\rvert-g\operatorname{sgn}s)$; bottom-edge transition $\gamma_N=\min(g_\ast,\xi_o)$ (§11). | derived at large $N$ by SCBA + ladder diagrams (§12), not proved; confirmed numerically on two-level, one-weak-channel and continuous (uniform, semicircle) $\Xi$ |
| The Brezin–Gross parameter is the band-centre self-energy of the wire, $cD^2=\eta^2$; $2g$ is the decay rate of the diffuson (§12). | SCBA reproduces the Brezin–Gross condition exactly |
| Gapless phase: $N\gamma_N\to\kappa=\dfrac1{2\eta^2\langle r^{-3}\rangle}+\dfrac{\sigma_H^2-\sigma_A^2}4$, $r=\sqrt{\xi^2+\eta^2}$ (§12.5). | from the diffusion constant of the ladder plus DMPK universality; agrees with simulations within errors (3–5%) |
| A proof of §12 (exactness of non-crossing diagrams; the link between the diffuson profile and $w_N$); the crossover at $\xi_0=D/2$. | open |

## 1. Lagrangian reduction

The span of the $N$ growing directions of $T$ is a maximal isotropic (Lagrangian) plane for
$\Sigma=\operatorname{diag}(I,-I)$. Every such plane is a graph $\{(a,Ua)\}$ with $U\in U(N)$, and $T$ acts by the Möbius map

$$U\ \mapsto\ (T_{21}+T_{22}U)(T_{11}+T_{12}U)^{-1}.$$

$U$ is the reflection matrix of the semi-infinite sample in the flux basis. At $\Xi=0$ its stationary
law is Haar (CUE), the standard semi-infinite DMPK result.

**SDE for $U$.** Insert $dT_{12}=\Xi\,dt+dB$, $dT_{21}=\Xi^\dagger dt+dB^\dagger$, $dT_{11}=d\alpha$, $dT_{22}=d\beta$ (Stratonovich):

$$dU=(\Xi^\dagger-U\Xi U)\,dt+U\big[(U^\dagger dB^\dagger-dB\,U)+(U^\dagger d\beta\,U-d\alpha)\big].$$

* Drift: $\Xi^\dagger-U\Xi U=2\nabla f(U)$ for $f=\operatorname{Re}\operatorname{Tr}\Xi U$, with the bi-invariant metric $\operatorname{Re}\operatorname{Tr}X^\dagger Y$.
* Noise: $dB\,U$ is Ginibre and independent of $U$, so $U^\dagger dB^\dagger-dB\,U$ is an isotropic anti-Hermitian
  Gaussian with variance $2\sigma_H^2/N$ per entry. Forward scattering adds $2\sigma_A^2/N$. Together this is
  Brownian motion on $U(N)$ with rate $2D/N$.

A gradient flow plus isotropic noise has a Gibbs stationary law:

$$\boxed{\ \pi(U)\ \propto\ \exp\Big(\frac{2N}{D}\operatorname{Re}\operatorname{Tr}\Xi U\Big)\,dU\ }\qquad\text{(exact, finite }N).$$

This is the BGW unitary-matrix model with external field $\Xi/D$. For $\Xi=\xi_0I$ it is the GWW
model with 't Hooft coupling $\lambda=D/\xi_0$, which has a third-order transition at $\xi_0=D/2$.

**Reduced cocycle.** The growth inside the plane is carried by $A=T_{11}+T_{12}U\in GL(N,\mathbb C)$:

$$dA=\big[\tfrac12\sigma_H^2+\Xi U\big]A\,dt+(dB\,U+d\alpha)A\qquad\text{(Stratonovich drift shown).}$$

The shift $\sigma_H^2/2$ comes from the correlation between the $dB$ in $A$ and the $dB$ driving $U$. The
positive exponents $\gamma_1\ge\dots\ge\gamma_N$ of $T$ are exactly the exponents of $A$. At $\Xi=0$ this reproduces
DMPK.

## 2. The sum rule $\Gamma_N$

Taking the trace of the drift of $A$ gives $\Gamma_N=\sigma_H^2N/2+\langle\operatorname{Re}\operatorname{Tr}\Xi U\rangle_\pi$. Large $N$ (Brezin–Gross),
with $a_i=\xi_i/D$ and $s_i=\sqrt{a_i^2+c}$:

$$F=\frac2N\sum_i s_i-\frac1{2N^2}\sum_{i,j}\ln(s_i+s_j)-c-\frac34,$$

$$c=0\ \text{ if }\ \frac1N\sum_i\frac1{a_i}\le2\ \text{(weak)},\qquad\text{otherwise }\ \frac1N\sum_i\frac1{s_i}=2\ \text{(strong)},$$

$$\frac1N\langle\operatorname{Re}\operatorname{Tr}\Xi U\rangle=\frac D2\,\frac{dF}{d\tau}\Big|_{\tau=1}\quad\text{under }a\to\tau a .$$

* $\Xi=\xi_0I$: $\langle\operatorname{Re}\operatorname{Tr}\Xi U\rangle/N=\xi_0^2/D$ for $\xi_0\le D/2$, and $\xi_0-D/4$ for $\xi_0\ge D/2$.
* Non-uniform $\Xi$: the strong phase is **not** simply $\operatorname{Tr}\Xi^\dagger\Xi/(ND)$. That is what I got wrong for
  the half-coupled case at first.

Checks at $D=\sigma_H^2=1$, $\sigma_A=0$. In the table:

- BG: Brezin–Gross at $N=\infty$;
- Gibbs MC: Metropolis on $\pi$, $N=16/32/64$;
- SDE: the full $U(N,N)$ simulation, $N=16/32/64$.

| $\Xi$ | BG ($N=\infty$) | Gibbs MC | SDE: $\Gamma_N/N-\tfrac12$ |
|---|---|---|---|
| $0$ | 0 | – | 0.030, 0.017, 0.009 |
| $0.5\,I$ | 0.25 | – | 0.272, 0.259, 0.255 |
| $I$ | 0.75 | 0.752, 0.751, 0.749 | 0.771, 0.757, 0.755 |
| $2\,I$ | 1.75 | – | 1.771, 1.756, 1.755 |
| $2\operatorname{diag}(I_{N/2},0)$ | 0.8214 ($c=0.081$) | 0.822, 0.821, 0.822 | 0.844, 0.830, 0.827 |

The SDE carries an extra $\approx0.5/N$ offset in every row, already visible at $\Xi=0$. It is a
finite-$N$ normalisation of the noise against $\sigma_H^2$, not a failure of the Gibbs law.

Transport meaning: $\sum_j\ln\mathcal T_j\approx-2L\Gamma_N$, so the decay of $\det t^\dagger t$ is known exactly. Only the
*smallest* term in that sum needs more than BGW.

## 3. $\gamma_N$: simulations

From `simulations/bottom_exponent.py` (full spectrum by QR, $dt=0.01$, $T=2000/1500/1000$); $D=1$.
$\gamma_N$ at $N=16/32/64$, statistical error $\pm0.003$–$0.007$. The prediction is $\sqrt{\xi_0(\xi_0-\tfrac12)}$ (§7, §10).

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

## 4. The two phases

**Gap criterion.** $\gamma_N$ stays $O(1)$ as $N\to\infty$ iff BGW is in its weak phase:

$$c=0\iff\int\frac{d\nu(\xi)}{\lvert\xi\rvert}\le\frac2D .$$

Derived for $\Xi=\xi_0I$ (§7, §10); for general $\Xi$ see §11–12. In the weak phase the eigenphases
of $U$ have a gap around $-1$; in the strong phase they cover the circle. A finite fraction of
uncoupled or weakly coupled channels makes the integral large and gives a gapless DMPK band.

**Weak phase.** The Bragg stop band survives disorder and the localisation length is
$N$-independent, unlike DMPK's $\xi_{\mathrm{loc}}\approx2N\ell$. For $\xi_0\gg D$,
$\gamma_N=\xi_0-\tfrac D4-\tfrac{D^2}{32\xi_0}+\dots$

**Strong phase.** $\gamma_N=\kappa(\nu,D)/N$, with $\kappa=\tfrac12$ at $\Xi=0$ (DMPK). At $\xi_0=0.25$ it is still
$\approx0.6$. For $\kappa$ see §12.5.

**A static picture is wrong.** "$\gamma_N>0$ iff $\min\operatorname{Re}\operatorname{spec}(\Xi U)>0$" fails: at $\xi_0=0.75$ the GWW
support reaches $\operatorname{Re}e^{i\theta}=1-D/\xi_0<0$, yet $\gamma_N\approx0.43$. The motion of $U$ matters (§6).

## 5. Why the top-exponent method does not reach $\gamma_N$

* The flow (5.5) of the main note closes for $k/N\to0$. At $k=N$ the plane has $O(N^2)$ degrees of
  freedom and the $O(k/N)$ diffusion mismatch is $O(1)$.
* At $k=N$ the geometry is special: the Lagrangian Grassmannian of $U(N,N)$ is the group $U(N)$, the
  drift is a gradient and the noise is bi-invariant. Hence the Gibbs law of §1.
* $\gamma_N=\Gamma_N-\Gamma_{N-1}$ needs one step below Lagrangian. For $\Xi=\xi_0I$ this is the $(N-1)$-block of §9.

## 6. From the Gibbs law to $\gamma_N$: the tangent cocycle

**Lemma (derivative of the Möbius action).** Let $U'=(T_{21}+T_{22}U)A^{-1}$ with $A=T_{11}+T_{12}U$ and
$T\in U(N,N)$. Then $T_{22}-U'T_{12}=U'A^{-\dagger}U^\dagger$. For the left-trivialised tangent $X=U^\dagger\delta U$ this gives

$$X'=A^{-\dagger}XA^{-1}.$$

*Proof.* Perturbing $U'A=T_{21}+T_{22}U$ gives $\delta U'=(T_{22}-U'T_{12})\,\delta U\,A^{-1}$. Then expand
$(U'A)^\dagger(T_{22}-U'T_{12})$ and use the $U(N,N)$ relations $T_{11}^\dagger T_{12}=T_{21}^\dagger T_{22}$ and
$T_{22}^\dagger T_{22}-T_{12}^\dagger T_{12}=I$. The result is $U^\dagger$. $\blacksquare$

So the reflection-matrix process $U(t)$, viewed as a random dynamical system on $U(N)$ (all initial
conditions driven by the same disorder), has Lyapunov spectrum $\{-(\gamma_i+\gamma_j)\}$. This gives two
consequences:

* **$\Gamma_N$ is a Liouville quantity.** The sum of the flow exponents is $-2N\Gamma_N$, and it equals
  $\mathbb E_\pi[\text{divergence}]$. The drift $2\nabla\operatorname{Re}\operatorname{Tr}\Xi U$ has divergence $2\Delta\operatorname{Re}\operatorname{Tr}\Xi U=-2N\operatorname{Re}\operatorname{Tr}\Xi U$, because
  matrix elements of $U$ are Laplacian eigenfunctions on $U(N)$. So a **one-point** average under $\pi$
  suffices. That is why the Gibbs law gives $\Gamma_N$.
* **$2\gamma_N$ is the slowest contraction rate.** It is the rate at which two reflection matrices
  driven by the same disorder synchronise: how fast the semi-infinite guide forgets its far
  boundary condition. This is a **two-point** (tangent) property and is not contained in $\pi$.
  The top tangent direction is $X\propto i\,yy^\dagger$, where $y$ is the least-expanded direction of $A$.

**Exact flag formula.** Each Oseledets/QR flag vector $f_j$ of $A$ inside the Lagrangian plane
satisfies

$$\gamma_j=\sigma_H^2\,\frac{2N-2j+1}{2N}+\mathbb E\operatorname{Re}\langle f_j,\Xi Uf_j\rangle .$$

The noise $dB\,U+d\alpha$ is isotropic given the past, so the Itô terms do not depend on the flag. They
are the DMPK ladder. Summing over $j$ gives back $\Gamma_N$, because $\sum_j\langle f_j,\Xi Uf_j\rangle=\operatorname{Tr}\Xi U$ for any
orthonormal flag. So the flag drops out only at $k=N$. For the bottom:

$$\boxed{\ \gamma_N=\frac{\sigma_H^2}{2N}+\mathbb E\operatorname{Re}\langle y,\Xi Uy\rangle,\qquad y=f_N\ }$$

$\gamma_N$ therefore needs the conditional law of $y$ given $U$, not just $\pi(U)$.

Numerical check, `simulations/flag_check.py` ($N=32$, $T=400$): $\gamma_j-\mathbb E\operatorname{Re}\langle f_j,\Xi Uf_j\rangle$ is
independent of $\xi_0$ within noise, for $j=1$ and $j=N$, at $\xi_0=0,\,0.25,\,0.75,\,1$.

**Where $y$ sits in $U$'s spectrum ($\Xi=\xi_0I$).** Let $\mu_y=\sum_a\lvert\langle a\vert y\rangle\rvert^2\delta_{\theta_a}$, with $e^{i\theta_a}$ the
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

## 7. Large-$N$ solution for $\Xi=\xi_0I$: the measure flow for the bottom direction

Level of rigour: the same as the main note's large-$N$ proof. Traces $\tfrac1N\operatorname{Tr}f(U)$ are replaced by
their GWW values, and $\langle y,f(U)y\rangle$ is treated as self-averaging. §10 reaches the weak-phase
result without this assumption.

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

The $\xi_0$ bracket is exactly "transport by $v=-2\xi_0\sin\theta$, plus selection $v'$, minus its mean" (§6).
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

**Calibration on the top exponent.** For $f_1$ only the selection sign flips, giving

$$\sqrt\Delta\,H'+\Big(2+\frac2{z^2}-\frac{2m}z\Big)H=2-\frac mz .$$

Expanding at $z=\infty$, the order $z^{-2}$ gives $2m^2+\lambda m-2=0$,
so $\xi_0m=\sqrt{\xi_0^2+D^2/16}-D/4=a_\ast-D/2$. This is the exact top result of the main note, in
both phases. The same flow gives both ends of the spectrum.

**Checks.** $\gamma_N$: table of §3. $\mu_y/\rho$ at $N=32$ (`flag_check.py`): at $\xi_0=0.25$, predicted
0.66 0.69 0.77 0.89 1.09 1.36 1.68 1.93, measured 0.70 0.73 0.80 0.91 1.07 1.31 1.61 1.82; at $\xi_0=1$,
predicted 0.84 0.91 1.07 1.40, measured 0.86 0.92 1.07 1.34.

**Missing for a theorem by this route.** The closure (concentration of $\tfrac1N\operatorname{Tr}R$ and $\langle y,Ry\rangle$, exchange
of limits); uniqueness among positive measures as a lemma; and for general $\Xi$ the resolvent of $U$ no
longer closes, because $\Xi U$ is not normal. §10 avoids the closure in the weak phase.

## 8. The block process (after Grabsch)

**Dictionary with Grabsch, arXiv:2611.34455.** His Riccati matrix $Z$ ↔ our $U$; his QR factor $Q$ ↔
our flag $F$; his $Y=Q^\dagger ZQ$ ↔ our $Y=F^\dagger UF$, with $\gamma_k=$ ladder $+\ \xi_0\langle\operatorname{Re}Y_{kk}\rangle$ (§6). As in his case
the law of $Y$ is not known, but the first $k$ columns of $Y$, $(X_1;X_2)$, form a closed process
when $\Xi=\xi_0I$. With only the inter-block rotation removed, the drift is

$$\partial X_1=\xi_0\big(1-X_1^2+X_2^\dagger X_2\big),\qquad\partial X_2=-2\xi_0X_2X_1,\qquad X_1^\dagger X_1+X_2^\dagger X_2=1 .$$

This is his (16) with $-E\to\xi_0$, on a compact manifold. Since $X_2^\dagger X_2=1-X_1^\dagger X_1$, the block
$X:=X_1$ alone is closed up to conjugation by $U(k)$. The partial sums are

$$\Gamma_k=\sum_{j\le k}\gamma_j=\sigma_H^2k\Big(1-\frac k{2N}\Big)+\xi_0\langle\operatorname{Re}\operatorname{Tr}X\rangle .$$

**Why Gibbs only at $k=N$.** The drift is the gradient of $\langle S,\cdot\rangle$ for a metric that weights the
root space $\alpha$ by $1/\alpha(H')$, with $H'=(1,\dots,1,0,\dots,0)$ ($k$ ones). The $K$-invariant noise weights all
root spaces equally. For isotropic $k$-planes of $U(N,N)$ the tangent roots have $\alpha(H')\in\{1,2\}$: the $k^2$
directions inside the block are twice as hot as the $4k(N-k)$ others. At $k=N$ only the value 2
occurs, so the law is Gibbs. For $GL(N)$ Grassmannians only the value 1 occurs, which is why the MBM
paper has a Gibbs law at every $k$. Grabsch's $T\Delta_{X_1}+\tfrac T2\Delta_{X_2}$ is the same $2:1$ structure.

**Example, $k=1$.** $x=\langle f_1,Uf_1\rangle$ is a diffusion in the unit disk (Itô, any $\sigma_A$; only $D$ enters):

$$dx=\big[\xi_0(2-x^2-\lvert x\rvert^2)-Dx\big]dt+d\eta,\qquad\mathbb E\lvert d\eta\rvert^2=\frac{2D}N\,dt,\qquad\mathbb E\,d\eta^2=-\frac{2D}N\,x^2\,dt .$$

**Scope.** The block closure needs $\Xi=\xi_0\times$ unitary. For anisotropic $\Xi$ see §11–12.

## 9. The stationary law of the block and all exponents at finite $N$ ($\Xi=\xi_0I$)

Notation: $t=\xi_0/D$, $s=D/N$, $\beta=2Nt$. $X=F_k^\dagger UF_k$ with $F_k$ an orthonormal basis of the span of the
top $k$ flag vectors; $X$ is defined up to conjugation by $U(k)$. $\mu_k(dX)$ is the law of $X$ at $\xi_0=0$,
the $k\times k$ corner of a Haar unitary.

### 9.1 Theorem

The stationary law of $X$ is $P_k(X)\,\mu_k(dX)/\mathcal Z_{N,k}$ with

$$\boxed{\ P_k(X)=\int_{U(k)}dV\ \lvert\det(1+V)\rvert^{2(N-k)}\ \exp\Big(2Nt\operatorname{Re}\operatorname{Tr}\big[(1+V)X\big]\Big)\ }\tag{9.1}$$

($dV$ Haar.) Equivalent forms (Appendix A.7), with $\Lambda$ Hermitian and $H$ positive Hermitian $k\times k$:

$$P_k(X)\propto\int d\Lambda\,\frac{\exp\big(4Nt\operatorname{Re}\operatorname{Tr}[(1+i\Lambda)^{-1}X]\big)}{\det(1+\Lambda^2)^{N}}\ \propto\int_{H>0}dH\,(\det H)^{2(N-k)}e^{-\operatorname{Tr}H}\,\big\lvert{}_0F_1^{(2)}(;N;Nt\,HX)\big\rvert^2 .\tag{9.2}$$

The last form is the analogue of Grabsch's (19).

* $k=N$: the weight is 1 and $\int dV\,e^{2Nt\operatorname{Re}\operatorname{Tr}VX}=Z_{\mathrm{BGW}}$ for unitary $X$, so $P_N\propto e^{2Nt\operatorname{Re}\operatorname{Tr}U}$: the
  Gibbs law of §1.
* $k=1$: a mixture of plane waves $e^{\operatorname{Re}(hx)}$ over the circle $h=2Nt(1+e^{i\theta})$ with weight $\lvert1+e^{i\theta}\rvert^{2N-2}$;
  equivalently $P_1(x)\propto\int_0^\infty d\tau\,\tau^{2N-2}e^{-\tau}\lvert{}_0F_1(;N;Nt\tau x)\rvert^2$.

### 9.2 Structure of the proof (details in Appendix A)

1. The process lives on the manifold of isotropic $k$-planes, a homogeneous space of
   $K=U(N)\times U(N)$. At $\xi_0=0$ its generator is $\tfrac{D}{2N}$ times the $K$-Laplacian (a Casimir argument).
   So the noise part $L_0$ is symmetric, depends only on $D$, and acts simply on plane waves.
2. The drift is a vector field with divergence $-(4N-2k)\,\xi_0\operatorname{Re}\operatorname{Tr}X$.
3. On a plane wave $e_h=e^{\operatorname{Re}\operatorname{Tr}hX}$ the adjoint generator acts by multiplication by an explicit
   function $T_h(X)$.
4. For $h=\beta(1+V)$, $T_h$ times the integrand of (9.1) is a total divergence on $U(k)$, of the vector
   field $V\mapsto V\,[(Xu)^\dagger-Xu]$, $u=1+V$. In the Cayley coordinate $\Lambda$ of (9.2) this field is affine:
   $\dot\Lambda=i(X^\dagger-X)-(X^\dagger\Lambda+\Lambda X)$. Integrating over $U(k)$ gives zero.

Independent checks of the result, not of the proof:

| check | result |
|---|---|
| $k=1$: (9.1) against the stationary PDE, symbolic in $N$ (`verify_density.py`) | zero residual through order $t^9$ |
| $k=1$: exact perturbation series of $\langle\operatorname{Re}x\rangle$ in rational arithmetic (`k1_series.py`, `k1_fit_ratios.py`) | equals the ${}_1F_2$ formula to order $t^{11}$ for $N=2,3,7$ |
| $k=2$: exact series of $\langle\operatorname{Tr}X\rangle$ from the generator on invariants (`k2_generator.py`, `k2_series.py`) | equals the $\mathcal Z_{N,2}$ formula as rational functions of $N$ at orders $t^2,t^4,t^6$; $N=3,4,5$ through $t^8$ |
| $k=N=2$ | $\mathcal Z_{2,2}=Z_{\mathrm{BGW}}^2$ through $t^8$ |

The $k=2$, $N=3$ case is $k=N-1$, the one needed for $\gamma_N$.

### 9.3 Partition functions and exponents

Integrating (9.1) against $\mu_k$, and using that $X$ is the $k\times k$ corner of $U$:

$$\mathcal Z_{N,k}(t)=\int_{U(k)}dV\,\lvert\det(1+V)\rvert^{2(N-k)}\,Z_N^{\mathrm{BGW}}\big[t(1+V)\oplus0_{N-k}\big],\qquad Z_N^{\mathrm{BGW}}[A]=\int_{U(N)}dU\,e^{N\operatorname{Tr}(AU+U^\dagger A^\dagger)} .\tag{9.3}$$

$Z_N^{\mathrm{BGW}}[A]$ depends only on the singular values of $A$. With $e^{i\varphi_j}$ the eigenvalues of $V$ these are
$a_j=2t\lvert\cos(\varphi_j/2)\rvert$, plus $N-k$ zeros, so

$$\mathcal Z_{N,k}\propto\int\prod_{j=1}^kd\varphi_j\ \prod_{i<j}\big\lvert e^{i\varphi_i}-e^{i\varphi_j}\big\rvert^2\ \prod_j\big(2\cos\tfrac{\varphi_j}2\big)^{2(N-k)}\ Z_N^{\mathrm{BGW}}(a_1,\dots,a_k,0,\dots,0).\tag{9.4}$$

**Exponents.** $h=\beta(1+V)$ is normal and $\int\mu_k(dX)\,X\,e_h(X)=h^\dagger\Phi(hh^\dagger)$ with $\Phi$ Hermitian, so
$\langle\operatorname{Re}\operatorname{Tr}VX\rangle=\langle\operatorname{Re}\operatorname{Tr}X\rangle$ in the joint measure of $(V,X)$. Hence $t\partial_t\ln\mathcal Z_{N,k}=4Nt\,\langle\operatorname{Re}\operatorname{Tr}X\rangle$ and

$$\boxed{\ \Gamma_k=\sigma_H^2k\Big(1-\frac k{2N}\Big)+\frac D{4N}\,t\,\partial_t\ln\mathcal Z_{N,k}(t),\qquad\gamma_k=\Gamma_k-\Gamma_{k-1}\ }\tag{9.5}$$

This is the analogue of Grabsch's (3).

* $k=1$: $Z_N^{\mathrm{BGW}}$ with a rank-one source is ${}_0F_1(;N;N^2a^2)$, and $\cos^2(\varphi/2)$ is Beta$(N-\tfrac12,\tfrac12)$ distributed
  under the weight $(2\cos\tfrac\varphi2)^{2N-2}d\varphi$. So $\mathcal Z_{N,1}={}_1F_2(N-\tfrac12;N,N;4N^2t^2)$ and

$$\gamma_1=\sigma_H^2\Big(1-\frac1{2N}\Big)+\frac D{4N}\,t\,\partial_t\ln{}_1F_2\big(N-\tfrac12;\,N,N;\,4N^2t^2\big).$$

  At $N=1$ this is the Bessel ratio $I_1(2t)/I_0(2t)$; as $N\to\infty$ it tends to the main-note value
  (at $t=1$: 0.7792, 0.7804, 0.7807, 0.78075 for $N=16,64,256,1024$, against 0.78078).
* $k=N$: $\mathcal Z_{N,N}=\int dU\,dV\,e^{2Nt\operatorname{Re}\operatorname{Tr}(U+VU)}=Z_{\mathrm{BGW}}(t)^2$, with $Z_{\mathrm{BGW}}=\det[I_{i-j}(2Nt)]$.
* Schur form, from the $H$-integral in (9.2): $\mathcal Z_{N,k}=\sum_{\ell(\kappa)\le k}(Nt)^{2\lvert\kappa\rvert}\langle s_\kappa(H^2)\rangle/([N]_\kappa^3h_\kappa)$, with $\langle\cdot\rangle$
  the Laguerre average, $\langle s_\mu(H)\rangle=s_\mu(1_k)[2N-k]_\mu$. This is the form used in the $k=2$ series check.
* Bottom exponent at finite $N$:

$$\gamma_N=\frac{\sigma_H^2}{2N}+\frac D{4N}\,t\,\partial_t\ln\frac{Z_{\mathrm{BGW}}(t)^2}{\mathcal Z_{N,N-1}(t)} .\tag{9.6}$$

## 10. $\gamma_N$ at large $N$ from the stationary law

This derivation uses (9.4)–(9.6), the Brezin–Gross large-$N$ formula, and free probability. It does not
use the self-averaging closure of §7. Take $D=1$ (so $t=\xi_0$); $\gamma_N$ scales with $D$.

**Saddle point.** Let $k=\kappa N$ and let $\rho$ be the density of the eigenphases $\varphi$ of $V$. Then
$\ln\mathcal Z_{N,k}=N^2F(\kappa,t)+O(N)$, $F=\max_\rho\mathcal S$, where, with $s(\varphi)=\sqrt{a(\varphi)^2+c}$ and $a=2t\lvert\cos\tfrac\varphi2\rvert$,

$$\mathcal S=\kappa^2\!\iint\!\rho\rho'\ln\lvert e^{i\varphi}-e^{i\varphi'}\rvert+2\kappa(1-\kappa)\!\int\!\rho\ln\lvert1+e^{i\varphi}\rvert+2\Big[\kappa\!\int\!\rho s+(1-\kappa)\sqrt c\Big]-\frac12\Big[\kappa^2\!\iint\!\rho\rho'\ln(s+s')+2\kappa(1-\kappa)\!\int\!\rho\ln(s+\sqrt c)+(1-\kappa)^2\ln2\sqrt c\Big]-c-\frac34 .$$

The first two terms are the Vandermonde and the weight in (9.4); the rest is Brezin–Gross for the
sources $(a_j)$ plus $N-k$ zeros. $\mathcal S$ is stationary in $c$. By (9.5),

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

in agreement with §7. Note $\gamma_N=\xi_0m_c$ with $m_c=\cos(\theta_c/2)$: the same $m$ as in §7.

**Strong phase ($t<\tfrac12$).** At $\kappa=1$ the Brezin–Gross constant is $c>0$ and

$$\Phi=4t^2+2c-2\!\int\!\rho^\ast s-2\sqrt c-2L+\int\!\rho^\ast\ln(s+\sqrt c)+{\mathrm{const}},\qquad\int\frac{\rho^\ast}{s}=2 .$$

I have not evaluated this in closed form. Numerically $t\partial_t\Phi=0$ within the accuracy of the method
(table), i.e. $\gamma_N\to0$, and $c=(1-4t^2)^2/4$ to three digits.

**Numerical check** (`gamma_N_saddle.py`). $\rho^\ast$ is sampled as the spectrum of $WU^\dagger$ with $U$ diagonal at the GWW
quantiles and $W$ a Haar-rotated copy (matrix size 1500; 400 for $t=0.52,\,0.55$). $L$ and the strong-phase
$\Phi$ are evaluated on that spectrum and differentiated in $t$ by finite differences.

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

The strong-phase rows scatter by $\pm0.01$ and change sign with the matrix size (size 400 gives
$-0.004,\,+0.003,\,-0.010$): they are zero within numerical noise, not to four digits. The identity
$L=2\Lambda-\ln2$ holds to $3\times10^{-4}$ at $t=0.6,\,0.75,\,1,\,2$ (size 800). The weak-phase rows test
only that identity and the closed form of $\Lambda$; the envelope steps above are algebra and are not
tested separately, except through the agreement with §7 and the simulations of §3.

**What this derivation assumes.** (i) The stationary law (9.1) at $k=N-1$, proved in Appendix A. (ii) The
Brezin–Gross formula with a macroscopic source and one zero eigenvalue, and the Coulomb-gas saddle
point. (iii) Asymptotic freeness of $U$ and $W$, which is standard. (iv) That $O(N)$ corrections to
$\ln\mathcal Z_{N,k}$ depend smoothly on $\kappa$, so that they contribute $O(1/N)$ to $\gamma_N$.

**Not done.** The strong-phase $\Phi$ in closed form; the coefficient $\kappa$ of $\gamma_N=\kappa/N$ from this formula
(§12.5 obtains it another way); the double-scaling
crossover at $\xi_0=D/2$ (both need the $O(N)$ term of $\ln(Z_{\mathrm{BGW}}^2/\mathcal Z_{N,N-1})$); the bulk density of exponents
$\gamma(\kappa)$ for $\kappa<1$, which needs the full saddle of $\mathcal S$.

## 11. General $\Xi$: the bottom formula (conjecture) and a bottom-edge transition

Notation: $\nu_+$ is the law of the singular values $\xi\ge0$ of $\Xi$, $\nu$ its symmetrisation (the spectral
law of $S$), $w_N$ the bottom flag vector in $\mathbb C^{2N}$, and $M_N(ds)=\langle w_N,E_S(ds)\,w_N\rangle$ its spectral
measure on $S$. The top vector has $M_1(ds)=(D/2)\,\nu(ds)/(a_\ast-s)$ (main note).

**Conjecture.** Let $g\in[0,\xi_{\min})$ solve

$$\boxed{\ \int d\nu_+(\xi)\,\frac{\xi}{\xi^2-g^2}=\frac2D\ }$$

* If $\int d\nu_+/\xi>2/D$ there is no root: $\gamma_N\to0$ (gapless). This is the Brezin–Gross criterion of §4.
* Otherwise $\gamma_N\to g$, and

$$M_N(ds)=\frac D2\,\frac{\nu(ds)}{\lvert s\rvert-g\operatorname{sgn}s}.$$

  The normalisation of $M_N$ is the equation for $g$, and $\int s\,M_N=g$ holds identically, so the form is
  self-consistent.
* If the left side is still below $2/D$ as $g\to\xi_{\min}$, then $\gamma_N\to\xi_{\min}$, with a condensate on
  the weakest channel. For one weak channel $\xi_o$ below a bulk with root $g_\ast$:

$$\gamma_N\to\min(g_\ast,\xi_o),\qquad\text{overlap}\to1-\frac D2\int d\nu_+\,\frac{\xi}{\xi^2-\xi_o^2}\quad(\xi_o<g_\ast).$$

This is the mirror image of the top result $\gamma_1-(\sigma_H^2-D/2)=\max(a_\ast,\xi_1)$: the same
house-of-cards form, with $a_\ast-s$ replaced by $\operatorname{sgn}(s)(s-g)$. For $\Xi=\xi_0I$ it reduces to the
derived result of §7 and §10, $g^2=\xi_0^2-D\xi_0/2$.

**Numerical tests** ($D=1$, $\sigma_A=0$). The predictions were fixed before the runs.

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

**Continuous bulk laws** (`bottom_bulk.py`, `bottom_bulk_analyse.py`; $N=64$, $T=600$, $D=1$).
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

**Equipartition.** The weights $(D/4N)/(\xi_i\mp g)$ are equivalent to two statements:

* every channel has the same local Rayleigh quotient, $\langle w_N,\Pi_iS\,w_N\rangle=g\,\langle w_N,\Pi_iw_N\rangle$ for all $i$
  ($\Pi_i$ projects on the two modes $\pm\xi_i$ of channel $i$);
* the channel weight is $m_i=\langle w_N,\Pi_iw_N\rangle=(D/N)\,\xi_i/(\xi_i^2-g^2)$.

Measured local quotients in four groups of channels: 0.255, 0.248, 0.254, 0.258 for
semicircle [0.4, 0.9] ($g=0.2575$); 0.370, 0.373, 0.378, 0.385 for uniform [0.45, 1.2]
($g=0.371$). The top vector has no such property (its local quotient is $\xi_i^2/a_\ast$).

In the $N$-channel language ($y$ the bottom direction of $A$, $M=\Xi U$ its generator, $a_i=\lvert y_i\rvert^2$)
the first statement reads $\operatorname{Re}\bar y_i(My)_i=g\,a_i$, and with the stationarity of $a_i$ the missing
identity becomes a flux balance:

$$\operatorname{Re}\langle y,[\Pi_i,M]\,y\rangle=\frac D2\Big(a_i-\frac1N\Big).$$

The right side is half the rate at which the noise relaxes $a_i$ to $1/N$. Not derived, and this
$N$-channel rewriting has not itself been checked numerically; the tested statements are the
weights and local quotients above.

**Gapless phase: the Brezin–Gross parameter.** For uniform [0.3, 0.6] the weights are symmetric,
$p_i^+\approx p_i^-$, and follow

$$N\,p_i^\pm=\frac{D/4}{\sqrt{\xi_i^2+cD^2}},\qquad\frac D2\int\frac{d\nu_+}{\sqrt{\xi^2+cD^2}}=1 .$$

The normalisation is exactly the Brezin–Gross condition $\tfrac1N\sum_i1/s_i=2$ of §2, so $c$ is their
parameter (here $cD^2=0.057$). Measured against predicted, in eight groups of channels:
0.612 0.595 0.543 0.509 0.474 0.445 0.419 0.403 against 0.627 0.583 0.543 0.507 0.475 0.447
0.421 0.398; the unregularised $(D/4)/\xi$ would give 0.785 … 0.430. One run only.

So in both phases the weights are $(D/2)\,\nu(s)/r(s)$ with a "rate" $r(s)$: $r=\lvert s\rvert-g\operatorname{sgn}s$ when
$c=0$, and $r=\sqrt{s^2+cD^2}$ when $g=0$. The bottom vector looks like the soft mode of the
Brezin–Gross saddle: massless with profile $1/s_i$ in the strong phase, and with gap $g$ in the
weak phase. This is consistent with §6, where $2\gamma_N$ is the slowest relaxation rate of $U$. It
suggests deriving this section's conjecture from the stability operator of the large-$N$ BGW solution
rather than from the vector flow. This is done in §12. (For $\Xi=\xi_0I$, §10 does obtain $\gamma_N$ from a Brezin–Gross saddle,
with the same $c$ appearing in the strong phase.)

**What is derived and what is not.** Write $J=2P_L-1$ (reflection across the Lagrangian plane;
$Jw_N=w_N$, $\Sigma J\Sigma=-J$). Then, in Stratonovich form,

$$dw_N=-J(S\,dt+d\mathcal H)\,w_N+\big(g\,dt+\langle w_N,d\mathcal H\,w_N\rangle\big)w_N+d\mathcal A\,w_N,$$

$$dJ=(S\,dt+d\mathcal H)-J(S\,dt+d\mathcal H)J+[d\mathcal A,J].$$

At large $N$ the noise gives the same mutation term as at the top, and for any test function $f$

$$\frac d{dt}\langle w_N,f(S)\,w_N\rangle=-2\operatorname{Re}\langle w_N,f(S)\,JS\,w_N\rangle+(2g-D)\langle w_N,f(S)\,w_N\rangle+D\!\int\!f\,d\nu .$$

This holds up to the usual self-averaging. The one term that does not close is
$\langle w_N,f(S)\,JS\,w_N\rangle$. The conjecture is equivalent to the stationary identity

$$\operatorname{Re}\big\langle w_N,\,f(S)\,(J-\operatorname{sgn}S)(S-g)\,w_N\big\rangle=-\frac D2\,\langle w_N,f(S)\,w_N\rangle\quad\text{for all }f,$$

i.e. $J$ may be replaced by $\operatorname{sgn}(S)$ at the cost of a shift $D/2$. **This is not derived.** It is
not the naive statement "the plane is frozen at $U=1$": the diagonal of $J$ in the eigenbasis of $S$
is $\operatorname{sgn}(s)\operatorname{Re}U_{ii}\ne\operatorname{sgn}(s)$, and the off-diagonal part contributes at the same order. For
$\Xi=\xi_0I$ the identity follows from §7.

Two leads for a derivation:

* $w_N\propto P_Lu$, where $u$ obeys the linear equation $du=-(S\,dt+dX^\dagger)u$.
* The flag-resolved matrix measure $W^\dagger E_S(ds)W$ in the QR gauge, where
  $dw_j=Sw_j-2\sum_{i<j}w_iH_{ij}-w_jH_{jj}$ with $H=W^\dagger SW$. A kinetic closure of its
  off-diagonal elements would also give the bulk of the Lyapunov spectrum.

## 12. Derivation of §11: self-consistent Born approximation and the diffuson

§11 follows from two standard large-$N$ statements about the *two-sided* Green's function of the
wire: the self-consistent Born approximation (SCBA) for its mean, and the ladder sum for its second
moment. The Brezin–Gross parameter $c$ is the SCBA self-energy, and $2g$ is the decay rate (the
"mass") of the diffuson. This is the precise version of "stability operator of the BGW saddle".
It is a derivation at the level of large-$N$ diagrammatics, not a proof; the assumptions are listed
in §12.7.

### 12.1 The wire as a massive Dirac Hamiltonian

$\partial_x\psi=(S+\dot{\mathcal H}+\dot{\mathcal A})\psi$ is the zero-energy equation $H\psi=0$ of the Hermitian operator

$$H=i\Sigma\,\partial_x-i\Sigma\big(S+\dot{\mathcal H}+\dot{\mathcal A}\big),\qquad -i\Sigma S=\begin{pmatrix}0&-i\Xi\\ i\Xi&0\end{pmatrix}.$$

This is an $N$-flavour Dirac fermion (right and left movers, velocity $\Sigma$) with mass matrix $\Xi$
and white-noise disorder of total strength $D$, each matrix element of variance $\propto1/N$. Energy
$E$ replaces $S$ by $S-iE\Sigma$. The clean wire is an insulator with gaps $\xi_i$; $\gamma_N$ is the inverse
localisation length at the band centre.

Let $D_-(x)=L(x)$ be the plane of solutions that decay to the left (the Lagrangian plane of §1,
a function of the disorder at $y<x$) and $D_+(x)$ the plane of solutions that decay to the right
(a function of the disorder at $y>x$, hence independent of $L(x)$; in law $D_+=\Sigma L'$ with $L'$ an
independent copy of $L$). With $\Pi_L$ the projector on $L$ along $D_+$ and $\Pi_R=1-\Pi_L$,

$$G(x,x')=K(x,x')\,i\Sigma,\qquad K(x,x')=\begin{cases}\ \ T(x,x')\,\Pi_R(x')&x>x'\\ -T(x,x')\,\Pi_L(x')&x<x'\end{cases}$$

and $\lVert K(x,x')\rVert\sim e^{-\gamma_N\lvert x-x'\rvert}$, because $\gamma_N$ is the slowest decay rate inside $D_+$ (forward) and
inside $L$ (backward).

### 12.2 Mean Green's function: SCBA reproduces Brezin–Gross

At large $N$ only non-crossing diagrams survive (the noise has the GUE index structure,
$\mathbb E\lvert dB_{ij}\rvert^2=\sigma_H^2dt/N$). For white noise the self-energy is local. In transfer form, $\bar K=\mathbb E K$ obeys
$(\partial_x-M)\bar K=\delta$ with

$$M=S-\eta_0\Sigma+\tfrac12\,\mathbb E\big[dX\,Q\,dX\big]/dt,\qquad Q=\Pi_R-\Pi_L=2K(x,x),\qquad dX=d\mathcal H+d\mathcal A,$$

($\eta_0\to0^+$ is the imaginary part of the energy; for the one-sided propagator $Q=1$ and this is
the usual Itô drift). The noise averages are

$$\mathbb E[d\mathcal H\,Q\,d\mathcal H]=\frac{\sigma_H^2dt}{N}\begin{pmatrix}\operatorname{tr}Q_{22}&0\\0&\operatorname{tr}Q_{11}\end{pmatrix},\qquad\mathbb E[d\mathcal A\,Q\,d\mathcal A]=-\frac{\sigma_A^2dt}{N}\begin{pmatrix}\operatorname{tr}Q_{11}&0\\0&\operatorname{tr}Q_{22}\end{pmatrix}.$$

Self-consistency: $Q=-\operatorname{sgn}M$. Try $M=S-\eta\Sigma$. Then $M^2=\Xi^2+\eta^2=:r^2$ (per channel
$r_i=\sqrt{\xi_i^2+\eta^2}$), $Q=-M/r$, $\operatorname{tr}Q_{11}=-\operatorname{tr}Q_{22}=\sum_i\eta/r_i$, and both noises add with the same sign:

$$\boxed{\ \eta=\eta_0+\frac D2\cdot\frac1N\sum_i\frac{\eta}{\sqrt{\xi_i^2+\eta^2}}\ }$$

* **Insulator**, $\eta=0$: always a solution; it is the stable one iff $\tfrac D2\int d\nu_+/\xi<1$. Then $\bar K$ is the
  clean propagator: the disorder does not renormalise the mean Green's function at all.
* **Metal**, $\eta>0$ with $\tfrac D2\int d\nu_+/\sqrt{\xi^2+\eta^2}=1$, when $\tfrac D2\int d\nu_+/\xi>1$.

This is exactly Brezin–Gross (§2): $s_i=r_i/D$, $c=\eta^2/D^2$, weak phase $=$ insulator, strong phase
$=$ metal. So $c$ is the square of the band-centre self-energy, and $2\eta/D=\tfrac1N\sum_i\eta/r_i$ is the density
of states at the band centre relative to the massless wire. In terms of §1, $Q_{11}=(1+W)(1-W)^{-1}$
with $W=U^\dagger U'$ ($U'$ the unitary of $D_+$), so $\eta\ne0$ means that $W$ has eigenphases at $0$.

### 12.3 Second moment: the diffuson gives $g$

Let $R(x)=\mathbb E\big[K(x,0)\,\rho\,K(x,0)^\dagger\big]$. The non-crossing diagrams for the second moment are the
ladder:

$$R(x)=\bar K(x)\rho\bar K(x)^\dagger+\int dy\ \bar K(x-y)\,\mathcal N[R(y)]\,\bar K(x-y)^\dagger,$$

$$\mathcal N[R]=\mathbb E[dX\,R\,dX^\dagger]/dt=\frac1N\begin{pmatrix}\sigma_H^2\operatorname{tr}R_{22}+\sigma_A^2\operatorname{tr}R_{11}&0\\0&\sigma_H^2\operatorname{tr}R_{11}+\sigma_A^2\operatorname{tr}R_{22}\end{pmatrix}.$$

*Insulator.* $\bar K(z)=\operatorname{sgn}(z)\,e^{-\lvert S\rvert\lvert z\rvert}P_{\mp}$, with $P_-$ ($z>0$) and $P_+$ ($z<0$) the projectors on the
modes $s=-\xi_i$ and $s=+\xi_i$. Since $\mathcal N[R]$ is a scalar in each block and $(P_\pm)_{11}=(P_\pm)_{22}=\tfrac12$ per
channel, only the total $\mathcal T(x)=\operatorname{tr}R(x)$ feeds back:

$$\mathcal T(x)=\mathcal T_0(x)+\frac D2\int dy\ \Big[\frac1N\sum_ie^{-2\xi_i\lvert x-y\rvert}\Big]\mathcal T(y).$$

Away from the source $\mathcal T\propto e^{-2g\lvert x\rvert}$ with

$$1=\frac D2\int d\nu_+(\xi)\int dz\,e^{-2\xi\lvert z\rvert+2gz}=\frac D2\int d\nu_+(\xi)\,\frac{\xi}{\xi^2-g^2},$$

which is the boxed equation of §11. The profile of the mode is the last rung of the ladder:
for $x>0$ channel $i$ carries $\tfrac{D}{4N}\big[P_-/(\xi_i-g)+P_+/(\xi_i+g)\big]$, i.e. the weights $(D/4N)/\lvert s\mp g\rvert$ of §11
(with the roles of $\pm$ exchanged by $\Sigma$, see §12.4).

If one channel has $\xi_o<g$, the unscattered term $\bar K\rho\bar K^\dagger\sim e^{-2\xi_ox}$ decays more slowly than the
ladder, so the rate is $\min(g,\xi_o)$, and the fraction of $\mathcal T$ in the unscattered term is
$1-\tfrac D2\int d\nu_+\,\xi/(\xi^2-\xi_o^2)$: the bottom-edge transition and its overlap.

*Metal.* Now $\bar K(z)=\operatorname{sgn}(z)e^{-r\lvert z\rvert}\tfrac12(1-\operatorname{sgn}(z)M/r)$. At $g=0$ the equation for $\mathcal T$ reads
$1=\tfrac D2\int d\nu_+/r$, which is the SCBA condition: the diffuson is massless, as the Ward identity
requires, and $\gamma_N\to0$. The profile is $\tfrac{D}{4N}\cdot\tfrac1{r_i}$ on both modes of channel $i$, the gapless weights
found in §11.

Both phases in one line: $\tfrac D2\int d\nu_+\,r/(r^2-g^2)=1$ with $r=\sqrt{\xi^2+\eta^2}$ and $\eta\,g=0$.

*Relation to the top exponent.* The top equation $\int d\nu(s)/(a_\ast-s)=2/D$ is the same ladder with the
one-sided propagator $\theta(z)e^{Sz}$. Both are $\int d\nu(s)/\lvert s-a\rvert=2/D$: $a=a_\ast$ above the spectrum of $S$
(causal propagator) and $a=g$ inside its gap (bounded propagator).

### 12.4 From the Green's function to $w_N$

For the *value* of $\gamma_N$ nothing more is needed: $\mathbb E\lVert K(x,0)\rVert^2\sim e^{-2\gamma_Nx}$ up to $O(1/N)$ in the rate.

For the *weights of $w_N$* one more step is needed. For $x'\to-\infty$, $K(x',t)\approx-\lvert\text{far}\rangle\langle a\rvert$ with
$a=\Pi_L(t)^\dagger w_N(t)$, so the ladder profile is the second moment of $a$ (weighted by $\lVert a\rVert^2$), not of
$w_N$ itself; $a=w_N-b$ with $b\in L^\perp$ fixed by $a\perp D_+$, and in the notation of §1
$a=\sqrt2\big((1-W)^{-1}\beta,\,-U'(1-W)^{-1}\beta\big)$ for $w_N=(\beta,U\beta)/\sqrt2$.

Numerically (`bottom_green.py`, $N=32$, two independent trajectories supply $L$ and $D_+$) the
normalised vector $a/\lVert a\rVert$ has the same weights as $w_N$ to three digits in every case tried:

| law of $\xi$ | $N p^\pm$ by channel group: prediction | $w_N$ | $a/\lVert a\rVert$ |
|---|---|---|---|
| two-level (1, 3) | 1.674, 0.120 / 0.140, 0.067 | 1.674, 0.120 / 0.139, 0.067 | 1.676, 0.120 / 0.138, 0.067 |
| two-level (0.4, 3) | 1.409, 0.093 / 0.418, 0.080 | 1.404, 0.092 / 0.423, 0.081 | 1.414, 0.092 / 0.413, 0.081 |
| uniform [0.45, 1.2] | 1.570, 0.714, 0.468, 0.348 / 0.286, 0.236, 0.202, 0.176 | 1.535, 0.756, 0.472, 0.372 / 0.274, 0.227, 0.195, 0.170 | 1.532, 0.754, 0.475, 0.369 / 0.275, 0.226, 0.197, 0.172 |
| semicircle [0.4, 0.9] | 1.077, 0.724, 0.565, 0.454 / 0.354, 0.307, 0.274, 0.245 | 1.070, 0.721, 0.549, 0.471 / 0.359, 0.308, 0.278, 0.244 | 1.069, 0.718, 0.563, 0.463 / 0.351, 0.311, 0.279, 0.247 |
| uniform [0.3, 0.6] (metal) | 0.598, 0.524, 0.464, 0.414 on both | 0.606, 0.545, 0.488, 0.432 / 0.586, 0.501, 0.445, 0.397 | 0.625, 0.549, 0.486, 0.431 / 0.568, 0.501, 0.443, 0.396 |

(first four numbers: modes $+\xi$; after the slash: modes $-\xi$; predictions use $D=1+1/N$.)
The $\lVert a\rVert^2$-weighted average agrees as well where $\lVert a\rVert^2$ is bounded (two-level cases, uniform
[0.45, 1.2]); for semicircle [0.4, 0.9] and in the metal $\lVert a\rVert^2$ has a heavy tail at $N=32$ (rare
near-resonances of $W$ at $1$) and the weighted average is dominated by a few samples.

Why $a$ and $w_N$ share their weights is **not derived**. A plausible reason: by the mirror symmetry
$x\to-x$, the ladder profile is also the second moment of the direction in $L(t)$ that is least
expanded over the *future*, while $w_N(t)$ is the direction least expanded over the *past*; the
$U$-process is a reversible gradient diffusion (§1), and for a reversible gradient flow the tangent
cocycle over a reversed path is the adjoint, which would make the two directions equal in law.

### 12.5 A new prediction: the $1/N$ coefficient in the gapless phase

In the metal the ladder gives a diffusion equation. Keeping both $\mathcal T=\operatorname{tr}R$ and the conserved
current $j=\operatorname{tr}\Sigma R$, the order-$q$ terms of the ladder give Fick's law $j=-\mathcal D\,\partial_x\mathcal T$ with

$$\mathcal D=\frac{\eta\,D\,\langle r^{-3}\rangle/4}{1+\tfrac12\eta^2\langle r^{-3}\rangle(\sigma_H^2-\sigma_A^2)},\qquad\langle r^{-3}\rangle=\int\frac{d\nu_+(\xi)}{(\xi^2+\eta^2)^{3/2}} .$$

With the Einstein relation (density of states $2\eta/D$ per channel relative to a clean lead) the
Ohmic conductance is $N\ell_{\mathrm{eff}}/L$ with $\ell_{\mathrm{eff}}=2\mathcal D\cdot2\eta/D$. A diffusive wire of the unitary class with this
$\ell_{\mathrm{eff}}$ has $\gamma_N=1/(2N\ell_{\mathrm{eff}})$ (DMPK), hence

$$\boxed{\ N\gamma_N\to\kappa=\frac1{2\eta^2\langle r^{-3}\rangle}+\frac{\sigma_H^2-\sigma_A^2}{4}\ }$$

Checks: $\Xi=0$ gives $\eta=D/2$ and $\kappa=\sigma_H^2/2$, the DMPK value. For $\Xi=\xi_0I$: $r=D/2$,
$\eta^2=D^2/4-\xi_0^2$, so $\kappa=\dfrac{D^3}{4(D^2-4\xi_0^2)}+\dfrac{\sigma_H^2-\sigma_A^2}4$, which diverges at the transition $\xi_0=D/2$.

Test (`kappa_gapless.py`, $\Xi=\xi_0I$, $\sigma_A=0$, $T=2\times10^4$, error from 20 blocks). The prediction was
fixed before these runs and uses the $D=\sigma_H^2=1+1/N$ of the simulation:

| $\xi_0$ | $\kappa$ at $N=\infty$, $D=1$ | $N=16$: predicted, measured $N\gamma_N$ | $N=32$: predicted, measured |
|---|---|---|---|
| 0 | 0.500 | 0.531, 0.543 ± 0.027 | 0.516, 0.552 ± 0.027 |
| 0.25 | 0.583 | 0.607, 0.619 ± 0.023 | 0.595, 0.569 ± 0.031 |
| 0.35 | 0.740 | 0.735, 0.731 ± 0.021 | 0.736, 0.725 ± 0.032 |
| 0.40 | 0.944 | 0.879, 0.866 ± 0.029 | 0.905, 0.872 ± 0.027 |

KAPPA_TABLE2

### 12.6 Energy dependence

With $S\to S-iE\Sigma$ the SCBA equation becomes $z=E+\tfrac D2\int d\nu_+\,z/\sqrt{\xi^2-z^2}$ for the complex
energy $z$, which gives the density of states and, through the same ladder, $\gamma_N(E)$. Not worked out
or tested here.

### 12.7 What is assumed

1. Non-crossing (SCBA and ladder) diagrams are exact at $N\to\infty$ for this disorder. Standard for
   $N$-orbital models; not proved here.
2. $2\gamma_N$ equals the decay rate of the second moment $\mathbb E\lVert K\rVert^2$. The finite-length exponent fluctuates
   by $O(1/N)$, so the two differ by $O(1/N)$. At finite $N$ the second moment also receives rare
   resonant contributions (heavy tail of $\lVert a\rVert^2$ above), which the large-$N$ limit suppresses.
3. For the weights of $w_N$: the identification of §12.4, tested numerically, not derived.
4. For $\kappa$: the Einstein relation and DMPK universality of the diffusive wire.

The closure identity of §11 for $\langle w_N,f(S)JSw_N\rangle$ then holds as a consequence, but it has not been
derived directly from the SDE for $(w_N,J)$.

## 13. Next steps

1. The strong-phase saddle of §10 in closed form.
2. The crossover at $\xi_0=D/2$ (double scaling), from the $O(N)$ term of $\ln(Z_{\mathrm{BGW}}^2/\mathcal Z_{N,N-1})$ or from
   the $1/N$ corrections to the ladder of §12. A determinantal form of (9.4) would help. ($\kappa$ itself is now given by §12.5.)
3. The full saddle of $\mathcal S$ in §10 for $\kappa<1$: the density of Lyapunov exponents for $\Xi=\xi_0I$.
4. §12 derives §11 by diagrammatics. Still missing: a proof that non-crossing diagrams are exact here; the
   step of §12.4 (why $\Pi_L^\dagger w_N$ and $w_N$ share their weights); a direct derivation of the closure identity
   from the SDE; the energy dependence of §12.6.
5. Run $N=128$ for $\xi_0=0.4,\,0.5,\,0.6$ to compare with item 2.
6. Other classes. In AI, $U=U^T$ (COE-type BGW). In AII, $U$ is self-dual. The Lagrangian
   reduction should hold, with $\beta$-dependent Gibbs weights.

## 14. Related work

From a literature search on 2026-12-18. The references were opened by a search agent; apart from
Grabsch's paper I have not re-read them myself, so check details before citing.

**Closest.**

* A. Grabsch, *Exact Lyapunov spectrum and localization length of the multichannel disordered
  Schrödinger equation*, arXiv:2611.34455 (Nov 2026). Class A, $H=-d^2/dx^2+W(x)$ with matrix
  white noise. Uses a QR-modified Riccati matrix with $\gamma_k=\langle Y_{kk}\rangle$ (the analogue of the flag
  formula in §6) and gets every exponent exactly. At large $N$ the smallest exponent is
  $\sqrt{d^2-J^2/(4d)}$ below a critical energy and 0 above, vanishing with exponent 1/4 and an
  $N^{-1/5}$ Painlevé-I crossover. Hermitian Riccati matrix; no Dirac mass, no unitary
  reflection matrix, no Gross–Witten law. **This is the main overlap and the source of the
  method of §8–9** (finite-$N$ formulas for all $\gamma_k$ as log-ratios of partition functions).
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

**Assessment.** The BGW reflection law, the $\Gamma_N$ sum rule in this form, the block law (9.1), and the
formula $\gamma_N\to\sqrt{\xi_0(\xi_0-D/2)}$ appear to be new. The phenomenon (a large-$N$ square-root gap in the
smallest exponent) is not: Grabsch's paper has it for the Schrödinger case.

## Appendix A. Proof of the block stationary law (9.1)

Setting: $\Xi=\xi_0I$, $1\le k\le N$, $s=D/N$, $\beta=2\xi_0/s=2Nt$. Throughout, $\{E_a\}$ is a basis of $u(n)$
(anti-Hermitian $n\times n$ matrices) orthonormal for $\langle A,B\rangle=-\operatorname{Tr}AB$. It satisfies the completeness relations

$$\sum_aE_a\,A\,E_a=-\operatorname{Tr}(A)\,1,\qquad\sum_aE_a^2=-n\,1,\qquad\sum_a\operatorname{Tr}(E_aA)\operatorname{Tr}(E_aB)=-\operatorname{Tr}(AB).\tag{A.1}$$

All formulas of this appendix are checked numerically in `simulations/proof_appendix.py`.

### A.1 The state space

Let $F_k$ ($N\times k$, orthonormal columns) span the top $k$ flag directions inside the Lagrangian plane,
and $C_k=UF_k$. The columns of $\binom{F_k}{C_k}$ span an isotropic $k$-plane of $\mathbb C^{2N}$, and every isotropic
$k$-plane arises this way, with $(F_k,C_k)$ unique up to $(F_k,C_k)\to(F_kg,C_kg)$, $g\in U(k)$. So the state
space is

$$\mathcal G_k=\{\text{isotropic }k\text{-planes}\}=\{(F_k,C_k)\}/U(k),\qquad X=F_k^\dagger C_k\ \ (\text{up to }X\to g^\dagger Xg).$$

The transfer matrix acts linearly on planes, so the process on $\mathcal G_k$ is Markov. This is the closure of §8.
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
  $K$-Laplacian; it is reversible although the $k=1$ diffusion of §8 looks irreversible in the
  coordinate $x$.)
* Only $D=\sigma_H^2+\sigma_A^2$ enters.
* By (A.2), on a function $\phi(X)$ lifted to pairs $(F_k,C_k)$, both factors of $K$ act through
  $X\to F_k^\dagger e^{\varepsilon a}C_k$, $a\in u(N)$, and

$$L_0\phi=s\sum_a\frac{d^2}{d\varepsilon^2}\Big|_0\phi\big(F_k^\dagger e^{\varepsilon E_a}C_k\big),\qquad s=\frac DN .\tag{A.3}$$

Check of (A.3) against the independently derived $k=2$ generator (`k2_generator.py`, $D=1$):
$L_0\operatorname{Tr}X=-\operatorname{Tr}X$, $L_0\operatorname{Tr}X^2=-2\operatorname{Tr}X^2-\tfrac2N(\operatorname{Tr}X)^2$, $L_0\operatorname{Tr}XX^\dagger=-2\operatorname{Tr}XX^\dagger+\tfrac{2k^2}N$. All three agree.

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
superposition (9.1), where the choice of lift does not matter.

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

*Remark (symmetric gauge).* With $\omega=0$ in A.3, and the noise written in the corresponding gauge, the
plane-wave symbol has more terms, and the total-derivative field is $\tfrac12(V\tilde G+\tilde GV)$ with
$\tilde G=M^\dagger-M$, $M=\tfrac12(uX+Xu)$. That version was found first, by a numerical fit, and is checked in
`proof_lemma.py`. It differs from Lemma A.3 by terms that integrate to zero against conjugation-invariant
weights.

### A.7 The Cayley transform: equivalent forms and the origin of the vector field

**$\Lambda$-form.** Put $V=(1-i\Lambda)(1+i\Lambda)^{-1}$ with $\Lambda$ Hermitian. Then $u=2(1+i\Lambda)^{-1}$,
$\lvert\det u\rvert^2=4^k/\det(1+\Lambda^2)$ and $dV\propto\det(1+\Lambda^2)^{-k}d\Lambda$, so

$$P_k(X)\propto\int d\Lambda\ \varrho_X(\Lambda),\qquad\varrho_X(\Lambda)=\det(1+\Lambda^2)^{-N}\exp\Big(2\beta\operatorname{Re}\operatorname{Tr}\big[(1+i\Lambda)^{-1}X\big]\Big).$$

From $\delta V=-\tfrac i2\,u\,\delta\Lambda\,u$ and (A.7), the field $\xi=VG$ becomes

$$\dot\Lambda=2i\,u^{-1}VG\,u^{-1}=i\,(X^\dagger-X)-(X^\dagger\Lambda+\Lambda X),$$

and Lemma A.3 reads $T\,\varrho_X=\xi_0\,\partial_\Lambda\!\cdot(\varrho_X\dot\Lambda)$ with the flat divergence. So in the Cayley coordinate the
field is affine: a constant plus the linear map $\Lambda\to-(X^\dagger\Lambda+\Lambda X)$, whose trace $-2k\operatorname{Re}\operatorname{Tr}X$ is the
divergence term.

**$H$-form.** For $\operatorname{Re}Z>0$ the matrix Laplace transform of ${}_0F_1^{(2)}$ is

$$\int_{H>0}dH\,(\det H)^{N-k}e^{-\operatorname{Tr}HZ}\,{}_0F_1^{(2)}(;N;HM)=\Gamma_k(N)\,(\det Z)^{-N}\,e^{\operatorname{Tr}(MZ^{-1})} .$$

With $Z=1+i\Lambda$ and $M=\beta X$, the function $\phi(H)=(\det H)^{N-k}e^{-\operatorname{Tr}H}{}_0F_1^{(2)}(;N;\beta HX)\,1_{H>0}$ has Fourier
transform $\hat\phi(\Lambda)=\Gamma_k(N)\det(1+i\Lambda)^{-N}e^{\beta\operatorname{Tr}[(1+i\Lambda)^{-1}X]}$, and $\lvert\hat\phi\rvert^2=\Gamma_k(N)^2\varrho_X$. By Parseval,

$$P_k(X)\propto\int d\Lambda\,\lvert\hat\phi(\Lambda)\rvert^2\propto\int_{H>0}dH\,(\det H)^{2(N-k)}e^{-2\operatorname{Tr}H}\,\big\lvert{}_0F_1^{(2)}(;N;\beta HX)\big\rvert^2 ,$$

which is (9.2) after $H\to H/2$. So Grabsch's variable $H$ is the Fourier dual of the Cayley coordinate of
$V$: multiplication by $\Lambda$ corresponds to $-i\partial_H$, and the affine field in $\Lambda$ corresponds to a
first-order operator in $H$, which is how the total derivative appears in his proof (his field is
$X_1H+HX_1-H^2$). I have not matched the two fields term by term, and the Laplace-transform identity is
quoted from the theory of matrix-argument hypergeometric functions, not re-derived here.

**What the Cayley form does not explain.** It shows the field is as simple as it could be, but it
does not derive the ansatz (9.1) from first principles. The ansatz was found from exact series for
$k=1,2$ (§9.2) and the analogy with Grabsch's (19).
