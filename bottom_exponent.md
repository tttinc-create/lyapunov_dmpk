# The bottom exponent $\gamma_N$ in coherent DMPK

*Companion to `dmpk_lyapunov_phase_transition.md`. Unitary class A, notation as there:*

$$dT=(S\,dt+\circ d\mathcal H+\circ d\mathcal A)\,T\ \text{ on } U(N,N),\qquad S=\begin{pmatrix}0&\Xi\\ \Xi^\dagger&0\end{pmatrix},\qquad D=\sigma_H^2+\sigma_A^2,\qquad \sigma_H^2=1/\ell .$$

The top-exponent theory follows a $k$-plane with $k$ fixed while $N\to\infty$. The smallest positive
exponent $\gamma_N$ lives at the other end, $k=N$, where the flow (5.5) of the main note says nothing.
$\gamma_N$ controls transport: $\langle\ln g\rangle\approx-2\gamma_N L$ at long distance, so $\xi_{\mathrm{loc}}=1/\gamma_N$.

Math is written with `$…$` and `$$…$$` (renders in the VS Code preview, GitHub and pandoc).

## 0. Summary

| statement | status |
|---|---|
| At $k=N$ the plane is the graph of a unitary $U$ (reflection matrix of a semi-infinite guide). $U$ obeys a closed gradient SDE on $U(N)$. | exact, derived |
| Its stationary law is the Brezin–Gross–Witten measure $\pi(U)\propto\exp\big(\tfrac{2N}{D}\operatorname{Re}\operatorname{Tr}\Xi U\big)$, at every $N$. | exact, checked numerically |
| $\Gamma_N=\sum_j\gamma_j=\sigma_H^2N/2+\langle\operatorname{Re}\operatorname{Tr}\Xi U\rangle_{\mathrm{BGW}}$, so $-\tfrac1L\langle\ln\det t^\dagger t\rangle\to2\Gamma_N$. | exact; large $N$ from Brezin–Gross, checked |
| $2\gamma_N$ is the synchronisation rate of the reflection matrix; $\gamma_j=$ DMPK ladder $+\ \mathbb E\operatorname{Re}\langle f_j,\Xi Uf_j\rangle$ (§6). | exact |
| $\Xi=\xi_0I$: $\gamma_N\to\sqrt{\xi_0(\xi_0-D/2)}$ for $\xi_0>D/2$, and $0$ below. | two derivations: measure flow with closure assumed (§7); saddle point of the exact finite-$N$ formula (§10). Numerics agree to $\approx1\%$ |
| $\Xi=\xi_0I$, all $k$, finite $N$: stationary law of the $k\times k$ block, $P_k(X)\propto\int_{U(k)}dV\,\lvert\det(1+V)\rvert^{2(N-k)}e^{2Nt\operatorname{Re}\operatorname{Tr}[(1+V)X]}$, $t=\xi_0/D$ (§9). | proved up to one algebraic identity, which is verified numerically for $k\le5$ and by hand for $k=1$ |
| Hence every exponent at every $N$: $\Gamma_k=\sigma_H^2k(1-\tfrac{k}{2N})+\tfrac{D}{4N}\,t\partial_t\ln\mathcal Z_{N,k}$; $\mathcal Z_{N,1}={}_1F_2(N-\tfrac12;N,N;4N^2t^2)$, $\mathcal Z_{N,N}=Z_{\mathrm{BGW}}^2$ (§9). | follows from the line above; checked against exact series for $k=1,2$ |
| General $\Xi$: $\gamma_N\to g$ with $\int d\nu_+\,\xi/(\xi^2-g^2)=2/D$; weights $(D/2)\nu/(\lvert s\rvert-g\operatorname{sgn}s)$; bottom-edge transition $\gamma_N=\min(g_\ast,\xi_o)$ (§11). | conjecture; confirmed numerically on two-level, one-weak-channel and continuous (uniform, semicircle) $\Xi$ |
| A derivation of §11; the $1/N$ coefficient $\kappa$ in the gapless phase; the crossover at $\xi_0=D/2$. | open |

So $\gamma_N$ *is* determined by $\Xi$, but through its whole singular-value law $\nu$, and through a
different functional from the top exponent. Top: $G_\nu(b+)=\int d\nu/(b-\xi)$ against $2/D$ (condensation at the
edge). Bottom: $\int d\nu/\lvert\xi\rvert$ against $2/D$ (the same resolvent at the centre).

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

## 3. $\gamma_N$: numerics

The data come from `simulations/bottom_exponent.py` (full spectrum by QR, $dt=0.01$,
$T=2000/1500/1000$). Cases $\Xi=\xi_0I$, plus the half-coupled case; $D=1$.

$\gamma_N$ at $N=16/32/64$ ($\pm\approx0.004$):

| $\xi_0$ | BG phase | $\gamma_N$ | $N\gamma_N$ | verdict |
|---|---|---|---|---|
| 0 | strong | 0.034, 0.018, 0.009 | 0.55, 0.59, 0.57 | gapless, DMPK |
| 0.25 | strong | 0.035, 0.019, 0.009 | 0.55, 0.61, 0.59 | gapless |
| 0.4 | strong (near crit.) | 0.060, 0.030, 0.021 | 0.96, 0.96, 1.33±0.24 | gapless? still in critical window |
| 0.5 | critical | 0.096, 0.085, 0.067 | 1.5, 2.7, 4.3 | crossover |
| 0.75 | weak | 0.435, 0.440, 0.434 | – | **gapped** |
| 1 | weak | 0.716, 0.717, 0.710 | – | **gapped** |
| 2 | weak | 1.745, 1.746, 1.734 | – | **gapped** |
| half, $\xi=2$ | strong ($c=0.08$) | 0.035, 0.019, 0.007 | 0.55, 0.60, 0.46 | gapless |

The GWW critical window is $\lvert\xi_0-D/2\rvert\lesssim N^{-2/3}$ ($\approx0.06$ at $N=64$), so $\xi_0=0.4$ is not yet
asymptotic. $\xi_0=0.25$ and $0.75$ are outside it and are unambiguous. The top exponent $\gamma_1$ matches the
main-note formula in all cases ($N=64$: within 0.01).

The half-coupled spectrum splits into two bands: a DMPK-like band $[0,\approx0.55]$ from the uncoupled
channels, and a Bragg band $[\approx2.1,\,2.65]$.

## 4. Theory of the two phases

**Gap criterion (conjecture).** $\gamma_N$ stays $O(1)$ as $N\to\infty$ iff BGW is in its weak phase:

$$c=0\iff\int\frac{d\nu(\xi)}{\lvert\xi\rvert}\le\frac2D .$$

In the weak phase the eigenphases of $U$ (the reflection phases) have a gap around $-1$, so $U$ is
"locked" near the polar factor of $\Xi^\dagger$. In the strong phase they cover the circle.

* Any finite fraction of uncoupled or weakly coupled channels (mass of $\nu$ near 0) makes the
  integral large. Those channels then form a gapless DMPK band, as in the half case.
* Heuristic: with $U$ locked, every direction feels a drift of order $\operatorname{Re}(\Xi U)>0$. With phases
  near $-1$ present, some directions feel a negative drift. The bottom exponent of a $U(N,N)$
  cocycle cannot go negative, so it is pinned at the $1/N$ level spacing.
* The naive static version of this ("$\gamma_N>0$ iff $\min\operatorname{Re}\operatorname{spec}(\Xi U)>0$") is **wrong**. At
  $\xi_0=0.75$ the GWW support reaches $\operatorname{Re}e^{i\theta}=1-D/\xi_0<0$, yet $\gamma_N\approx0.44$. The motion
  of $U$ matters. This is the same lesson as at the top: the static-$U$ mean field misses the
  exact $a_\ast$ by 0.02–0.07.

**Deep weak phase ($\xi_0\gg D$).** Here $U\approx I$ plus small fluctuations, and $A$ is approximately
$e^{\langle\operatorname{Re}\operatorname{Tr}\Xi U\rangle t/N}$ times Brownian motion on $GL(N,\mathbb C)$. The latter has an equally spaced spectrum
of width $\sigma_H^2$. Hence

$$\gamma_j\approx\frac1N\langle\operatorname{Re}\operatorname{Tr}\Xi U\rangle+\sigma_H^2\Big(1-\frac{j-\frac12}{N}\Big),\qquad\gamma_N\approx\xi_0-\frac D4 .$$

The exact large-$N$ value (§7, §10) is $\sqrt{\xi_0(\xi_0-D/2)}=\xi_0-\tfrac D4-\tfrac{D^2}{32\xi_0}+\dots$ The spectrum is
symmetric about its mean only approximately: to $O(10^{-2})$ in the deep phases, but at $\xi_0=0.4$–$0.5$ the
asymmetry is 0.06–0.13 and does not shrink with $N$.

Physically, the Bragg stop band survives disorder. The bulk transmission decay rate per channel
is $\xi_0$ times the GWW Wilson loop $W(\lambda=D/\xi_0)=1-\lambda/4$. The localisation length is
$N$-independent, unlike DMPK's $\xi_{\mathrm{loc}}\approx2N\ell$.

**Strong phase.** $\gamma_N=\kappa(\nu,D)/N$. $\kappa=\tfrac12$ at $\Xi=0$ (DMPK, $\xi_{\mathrm{loc}}=2N\ell$); at $\xi_0=0.25$ it is
still $\approx0.6$ (no measurable change). Near the transition finite-$N$ data grow ($\xi_0=0.4$: $0.96\to1.33$;
$\xi_0=0.5$: $N\gamma_N=1.5,\,2.7,\,4.3$), consistent with a critical crossover. Guessed closed forms
(e.g. $\tfrac12/\sqrt{1-4\xi_0^2/D^2}$) do not fit within errors. $\kappa$ is open.

## 5. Why the top-exponent method does not reach $\gamma_N$, and what replaces it

* The flow (5.5) closes for $k/N\to0$. At $k=N$ the plane has $O(N^2)$ degrees of freedom, and the
  $O(k/N)$ diffusion mismatch of the main note is $O(1)$.
* What replaces it is the special geometry at $k=N$. The Lagrangian Grassmannian of $U(N,N)$ is
  the group $U(N)$ itself. The drift $S$ becomes a gradient there, and the noise becomes
  bi-invariant. This is why an exact Gibbs law exists at $k=N$ and at no intermediate $k$.
* $\gamma_N=\Gamma_N-\Gamma_{N-1}$ needs one step below Lagrangian: the pair $(U,y)$, with $y$ the least
  expanded direction of $A$, i.e. the top direction of $A^{-\dagger}$. For $\Xi=\xi_0I$ this is solved in two
  ways: a large-$N$ closure (§7) and an exact stationary law for the $(N-1)$-block (§9–10).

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
their GWW values, and $\langle y,f(U)y\rangle$ is treated as self-averaging. §10 reaches the same result
without this assumption.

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

**Checks.** $D=1$. $\gamma_N$ values are at $N=16/32/64$; the $\mu_y/\rho$ rows are at $N=32$
(`flag_check.py`).

| quantity | predicted | measured |
|---|---|---|
| $\gamma_N$, $\xi_0=0.55$ (inside the critical window) | 0.1658 | 0.183, 0.182, 0.186 |
| $\gamma_N$, $\xi_0=0.6$ | 0.2449 | 0.242, 0.251, 0.251 |
| $\gamma_N$, $\xi_0=0.75$ | 0.4330 | 0.435, 0.440, 0.434 |
| $\gamma_N$, $\xi_0=1$ | 0.7071 | 0.716, 0.717, 0.710 |
| $\gamma_N$, $\xi_0=1.5$ | 1.2247 | 1.235, 1.235, 1.228 |
| $\gamma_N$, $\xi_0=2$ | 1.7321 | 1.745, 1.746, 1.734 |
| $\mu_y/\rho$, $\xi_0=0.25$ (8 bins in $\lvert\theta\rvert$) | 0.66 0.69 0.77 0.89 1.09 1.36 1.68 1.93 | 0.70 0.73 0.80 0.91 1.07 1.31 1.61 1.82 |
| $\mu_y/\rho$, $\xi_0=1$ (4 bins) | 0.84 0.91 1.07 1.40 | 0.86 0.92 1.07 1.34 |

Statistical errors are ±0.003–0.007. At $\xi_0=0.55$ the measured value sits 0.02 above the
prediction and does not move between $N=16$ and $64$. The critical point itself converges
slowly ($\xi_0=0.5$: 0.096, 0.085, 0.067 against a limit of 0), so this is plausibly finite-$N$
rounding of the square-root onset, but it is **not confirmed**; $N\ge128$ near the transition
would settle it.

**What is still missing for a theorem by this route.**

1. Justifying the closure: concentration of $\tfrac1N\operatorname{Tr}R$ and of $\langle y,Ry\rangle$, and exchange of $N\to\infty$
   with $t\to\infty$. This is the same gap as in the main note. (§10 avoids it.)
2. Uniqueness of the stationary solution among positive measures is argued above but not
   written as a lemma (odd integer exponents $\ge3$ need to be excluded in general).
3. A soft rigorous bound is already available for $\xi_0>D$: $\gamma_N\ge\xi_0\,\mathbb E[\min_a\cos\theta_a]\to\xi_0-D$,
   since $U$'s eigenvalues stay in the GWW arc up to probability $e^{-cN}$.
4. General $\Xi$: $\Xi U$ is not normal, and the resolvent of $U$ no longer closes (see §11).
5. The $1/N$ coefficient $\kappa$ in the strong phase requires the next order of the same equation.

## 8. Block method (after Grabsch)

**Dictionary with Grabsch, arXiv:2611.34455.** His Riccati matrix $Z$ ↔ our $U$; his QR factor $Q$ ↔
our flag $F$; his $Y=Q^\dagger ZQ$ ↔ our $Y=F^\dagger UF$, with $\gamma_k=$ ladder $+\ \xi_0\langle\operatorname{Re}Y_{kk}\rangle$ (§6). As in his case
the law of $Y$ is not known, but the first $k$ columns of $Y$, $(X_1;X_2)$, form a closed process
when $\Xi=\xi_0I$. With only the inter-block rotation removed, the drift is

$$\partial X_1=\xi_0\big(1-X_1^2+X_2^\dagger X_2\big),\qquad\partial X_2=-2\xi_0X_2X_1,\qquad X_1^\dagger X_1+X_2^\dagger X_2=1 .$$

This is his (16) with $-E\to\xi_0$, on a compact (Stiefel) manifold. The partial sums are

$$\Gamma_k=\sum_{j\le k}\gamma_j=\sigma_H^2k\Big(1-\frac k{2N}\Big)+\xi_0\langle\operatorname{Re}\operatorname{Tr}X_1\rangle .$$

**Why Gibbs only at $k=N$.** The drift is the gradient of $\langle S,\cdot\rangle$ for a metric that weights the
root space $\alpha$ by $1/\alpha(H')$, with $H'=(1,\dots,1,0,\dots,0)$ ($k$ ones) labelling the $k$-plane orbit. The
$K$-invariant noise weights all root spaces equally. For isotropic $k$-planes of $U(N,N)$ the tangent
roots have $\alpha(H')\in\{1,2\}$: the $k^2$ directions inside the block are twice as hot as the $4k(N-k)$
others. At $k=N$ only the value 2 occurs, so the law is Gibbs (BGW). For $GL(N)$ Grassmannians
only the value 1 occurs, which is why the MBM paper has a Gibbs law at every $k$. Grabsch's
$T\Delta_{X_1}+\tfrac T2\Delta_{X_2}$ is the same $2:1$ structure.

**$k=1$ diffusion.** $x=\langle f_1,Uf_1\rangle$ is a closed diffusion in the unit disk (Itô, any $\sigma_A$):

$$dx=\big[\xi_0(2-x^2-\lvert x\rvert^2)-Dx\big]dt+d\eta,\qquad\mathbb E\lvert d\eta\rvert^2=\frac{2D}N\,dt,\qquad\mathbb E\,d\eta^2=-\frac{2D}N\,x^2\,dt .$$

Only $D$ enters. The radial noise variance is $(D/N)(1-r^2)$ and the tangential one $(D/N)(1+r^2)$,
so the process is not reversible. For a density $P$ with respect to the Haar weight
$(1-\lvert x\rvert^2)^{N-2}d^2x$ the stationary equation is

$$L_0P-\xi_0\big[(2-x^2-\lvert x\rvert^2)\,\partial P+{\mathrm{c.c.}}\big]+2(2N-1)\,\xi_0\operatorname{Re}(x)\,P=0,$$

$$L_0=\frac{2D}N\,\partial\bar\partial-D\,(x\partial+\bar x\bar\partial)-\frac DN\,(x^2\partial^2+\bar x^2\bar\partial^2).$$

Checks of this equation: Haar is stationary at $\xi_0=0$; $N=1$ gives the Bessel ratio $I_1/I_0$;
$N\to\infty$ gives the main-note value.

**Exact top exponent.** With $t=\xi_0/D$ and $m=\mathbb E\operatorname{Re}x$,

$$\boxed{\ \gamma_1=\sigma_H^2\Big(1-\frac1{2N}\Big)+\frac D{4N}\,t\,\partial_t\ln{}_1F_2\big(N-\tfrac12;\,N,N;\,4N^2t^2\big)\ }$$

How it was found: perturbation theory in $\xi_0$ on monomials, in exact rational arithmetic
(`simulations/k1_series.py`). The coefficients of $\exp(4N\!\int\!m\,dt)=\sum_nz_nt^{2n}$ satisfy
$z_n/z_{n-1}=2N^2(2N+2n-3)/\big(n(N+n-1)^2\big)$ for $n\le6$ and $N\le12$
(`k1_fit_ratios.py`). §9 now derives it from the stationary density.

Further checks (`k1_check.py`):

* $N=1$: ${}_1F_2(\tfrac12;1,1;4t^2)=I_0(2t)^2$, so $m=I_1(2t)/I_0(2t)$, the $k=N=1$ Gibbs value.
* $N\to\infty$: $m\to\sqrt{1+1/16t^2}-1/4t$. At $t=1$: 0.7792, 0.7804, 0.7807, 0.78075 for
  $N=16,\,64,\,256,\,1024$, against 0.78078.
* Simulations: agreement at the 0.01–0.02 level for $N=16$–$64$, which is the simulation's
  accuracy; not a sharp test.

**Scope.** The block closure needs $\Xi=\xi_0\times$ unitary. For anisotropic $\Xi$ the only tools are the
large-$N$ flows: (5.5) of the main note for the top, and the conjecture of §11 for the bottom.

## 9. The stationary law of the block for every $k$ ($\Xi=\xi_0I$)

Notation: $t=\xi_0/D$, $s=D/N$, $\beta=2Nt=2\xi_0/s$. $X$ is the $k\times k$ block $X_1=F_k^\dagger UF_k$, where
$F_k$ is an orthonormal basis of the span of the top $k$ flag vectors. $X$ is defined up to conjugation
by $U(k)$; only conjugation-invariant functions of $X$ matter. $\mu_k(dX)$ is the law of $X$ at $\xi_0=0$
(the $k\times k$ corner of a Haar unitary; $\mu_k\propto\det(1-X^\dagger X)^{N-2k}d^2X$ when $N\ge2k$).

### 9.1 Statement

**Claim.** The stationary law of $X$ is $P_k(X)\,\mu_k(dX)/\mathcal Z_{N,k}$ with

$$\boxed{\ P_k(X)=\int_{U(k)}dV\ \lvert\det(1+V)\rvert^{2(N-k)}\ \exp\Big(2Nt\operatorname{Re}\operatorname{Tr}\big[(1+V)X\big]\Big)\ }\tag{9.1}$$

($dV$ is Haar measure.) It is positive and conjugation invariant. The stationary law is unique because the
process is a non-degenerate diffusion on a compact space.

* $k=N$: $\mu_N$ is Haar on $U(N)$, the weight is 1, and $\int dV\,e^{2Nt\operatorname{Re}\operatorname{Tr}VX}=Z_{\mathrm{BGW}}$ for unitary $X$. So
  $P_N=Z_{\mathrm{BGW}}\,e^{2Nt\operatorname{Re}\operatorname{Tr}U}$: the Gibbs law of §1.
* $k=1$: $V=e^{i\theta}$, so $P_1$ is a mixture of plane waves $e^{\operatorname{Re}(hx)}$ over the circle $h=2Nt(1+e^{i\theta})$,
  with weight $\lvert1+e^{i\theta}\rvert^{2N-2}$. Expanding gives the series found earlier,

$$P_1(x)\propto\sum_{a,b\ge0}\frac{(2N-1)_{a+b}}{(N)_a(N)_b\,a!\,b!}\,(Ntx)^a(Nt\bar x)^b=\frac1{\Gamma(2N-1)}\int_0^\infty d\tau\,\tau^{2N-2}e^{-\tau}\,\big\lvert{}_0F_1(;N;Nt\tau x)\big\rvert^2 .$$

* The $\tau$-integral is the $k=1$ case of a Grabsch-type form (his (19)),
  $P_k\propto\int_{H>0}dH\,(\det H)^{2(N-k)}e^{-\operatorname{Tr}H}\,\lvert{}_0F_1^{(2)}(;N;Nt\,HX)\rvert^2$, with $H$ positive Hermitian
  $k\times k$. Writing ${}_0F_1^{(2)}$ as a Gaussian integral and using a Cayley transform $H\mapsto V$ turns it into
  (9.1). I have not written that computation out here; (9.1) is the form that is proved below.

### 9.2 Proof

**Step 1: the stationarity equation.** In the gauge where the basis $F_k$ is rotated symmetrically, the generator on
functions of $X$ is $L=L_0+\xi_0\,B\cdot\nabla$, with drift field

$$B(X)=2-X^2-\tfrac12\big(X^\dagger X+XX^\dagger\big)$$

and $L_0$ the generator at $\xi_0=0$ (noise plus its Itô drift $-DX+\tfrac s2(kX-\operatorname{Tr}X)$). Two facts:

* $L_0$ is symmetric in $L^2(\mu_k)$ on conjugation-invariant functions. Checked exactly for $k=2$,
  $N=4,5,7$, on all 324 pairs of invariant monomials of degree $\le3$ (rational arithmetic); for
  $k=1$ it follows from the explicit $L_0$ of §8. Not proved for general $k$.
* $\operatorname{div}_{\mu_k}B=-(4N-2k)\operatorname{Re}\operatorname{Tr}X$ (computed from the determinant form of $\mu_k$).

So a density $P$ with respect to $\mu_k$ is stationary iff

$$\tilde LP:=L_0P-\xi_0\,B\cdot\nabla P+\xi_0(4N-2k)\operatorname{Re}\operatorname{Tr}X\cdot P=0 .\tag{9.2}$$

For $k=1$ this is the equation of §8.

**Step 2: plane waves.** For a $k\times k$ matrix $h$ let $e_h(X)=\exp(\operatorname{Re}\operatorname{Tr}hX)$ and $Q=Xh+hX$. Itô calculus gives
$\tilde Le_h=T_h(X)\,e_h$ with

$$T_h=-D\operatorname{Re}\operatorname{Tr}(hX)+\frac s2\Big(k\operatorname{Re}\operatorname{Tr}(hX)-\operatorname{Re}\big(\operatorname{Tr}X\operatorname{Tr}h\big)\Big)-\frac s8\operatorname{Re}\operatorname{Tr}Q^2+\frac14\,\mathcal E_h-\xi_0\operatorname{Re}\operatorname{Tr}\big(h\,B(X)\big)+\xi_0(4N-2k)\operatorname{Re}\operatorname{Tr}X,$$

$$\mathcal E_h=s\Big[2\operatorname{Tr}h^\dagger h+\tfrac12\operatorname{Tr}Q^\dagger Q+\operatorname{Re}\operatorname{Tr}(h^\dagger X^\dagger hX)-\operatorname{Tr}(h^\dagger X^\dagger Xh)-\operatorname{Re}\operatorname{Tr}(h^\dagger XhX^\dagger)-\operatorname{Tr}(h^\dagger hXX^\dagger)\Big].$$

$\mathcal E_h$ is the quadratic variation $\mathbb E\lvert d\operatorname{Tr}hX\rvert^2/dt$ and $-\tfrac s2\operatorname{Re}\operatorname{Tr}Q^2$ is $\operatorname{Re}\mathbb E(d\operatorname{Tr}hX)^2/dt$. For $k=1$ and
$D=1$ this reduces to

$$T_h=\xi_0\Big[(2N-1)(x+\bar x)+h\big(\tfrac{x^2}2+\tfrac{x\bar x}2-1\big)+{\mathrm{c.c.}}\Big]+\frac{\lvert h\rvert^2}{2N}-\operatorname{Re}(hx)-\frac{h^2x^2+\bar h^2\bar x^2}{4N}.$$

**Step 3: the lemma.** Put $h=\beta(1+V)$ with $V\in U(k)$, and

$$w(V)=\lvert\det(1+V)\rvert^{2(N-k)},\qquad e(V)=e^{\beta\operatorname{Re}\operatorname{Tr}[(1+V)X]},\qquad M=\tfrac12\big[(1+V)X+X(1+V)\big],\qquad G=M^\dagger-M .$$

$G$ is anti-Hermitian, so $\xi(V)=\tfrac12(VG+GV)$ is a tangent vector field on $U(k)$.

> **Lemma.** $\ T_{\beta(1+V)}(X)\;w\,e=\xi_0\,\operatorname{div}_{U(k)}\big(w\,e\,\xi\big)$ for all $V\in U(k)$ and all $X$.

Explicitly, with $\delta V=\tfrac12(VG+GV)$,

$$T_{\beta(1+V)}=\xi_0\Big[\beta\operatorname{Re}\operatorname{Tr}(\delta V\,X)+2(N-k)\operatorname{Re}\operatorname{Tr}\big((1+V)^{-1}\delta V\big)+\operatorname{div}\xi\Big].$$

**Step 4: conclusion.** $P_k=\int dV\,w\,e$, so $\tilde LP_k=\int dV\,w\,T\,e=\xi_0\int_{U(k)}\operatorname{div}(w\,e\,\xi)\,dV=0$, since $U(k)$ is
compact without boundary and $w\,e\,\xi$ is smooth. $\blacksquare$

**The case $k=1$ by hand.** $V=v=e^{i\theta}$, $G=-2i\operatorname{Im}\big((1+v)x\big)$, and the lemma reads

$$T_{\beta(1+v)}(x)\,w\,e=\xi_0\,\partial_\theta\Big[-2\operatorname{Im}\big((1+e^{i\theta})x\big)\,\lvert1+e^{i\theta}\rvert^{2N-2}\,e^{2Nt\operatorname{Re}[(1+e^{i\theta})x]}\Big].$$

Carrying out the derivative reproduces the $k=1$ form of $T_h$ term by term. The mechanism: the terms of $T$
that are quadratic in $h$ and those linear in $h$ cancel only after integration over the circle, and the weight
$\lvert1+v\rvert^{2N-2}$ supplies the $(2N-1)\operatorname{Re}x$ term.

### 9.3 What is proved and what is checked

| ingredient | status |
|---|---|
| $T_h$ formula (Step 2) | derived by hand (Itô calculus in the symmetric gauge) |
| Lemma, $k=1$ | proved by hand |
| Lemma, $k\ge2$ | polynomial identity in the entries of $X$, $V$; verified numerically to relative $2\times10^{-11}$ at random $X$, $V$ for $k=1,\dots,5$, $N\in\{k,k+1,2k+1,3k+2\}$, $\xi_0\in\{0.15,0.8\}$ (`proof_lemma.py`). No algebraic proof yet. |
| $L_0$ symmetric on invariant functions | exact check for $k=2$ (`proof_L0_symmetry.py`); not proved in general |
| $\int_{U(2)}dV\,w\,T\,e=0$ | direct quadrature: $10^{-13}$–$10^{-16}$ against $\int w\lvert T\rvert e\sim1$–$300$ (`proof_int.py`) |
| $k=1$ density solves (9.2) | symbolic in $N$ through order $t^9$ (`verify_density.py`) |
| $k=2$ normalisation against the exact perturbation series of $\langle\operatorname{Tr}X\rangle$ | equal as rational functions of $N$ at orders $t^2,t^4,t^6$; $N=3,4,5$ through $t^8$ (`k2_series.py`) |

The $k=2$ series check is independent of Steps 1–3: it uses only the generator on invariants
(`k2_generator.py`). It includes $N=3$, which is the case $k=N-1$ needed for $\gamma_N$.

The lemma was found by a least-squares fit of $T$ over left- and right-invariant candidate fields. A single
left or right field does not work for $k\ge2$; the symmetric combination does, with residual $10^{-11}$.

### 9.4 Partition functions and all exponents at finite $N$

Integrating (9.1) against $\mu_k$, and using that $X$ is the $k\times k$ corner of $U$:

$$\mathcal Z_{N,k}(t)=\int_{U(k)}dV\,\lvert\det(1+V)\rvert^{2(N-k)}\,Z_N^{\mathrm{BGW}}\big[t(1+V)\oplus0_{N-k}\big],\qquad Z_N^{\mathrm{BGW}}[A]=\int_{U(N)}dU\,e^{N\operatorname{Tr}(AU+U^\dagger A^\dagger)} .\tag{9.3}$$

$Z_N^{\mathrm{BGW}}[A]$ depends only on the singular values of $A$. With $e^{i\varphi_j}$ the eigenvalues of $V$ these are
$a_j=2t\lvert\cos(\varphi_j/2)\rvert$, plus $N-k$ zeros, so

$$\mathcal Z_{N,k}\propto\int\prod_{j=1}^kd\varphi_j\ \prod_{i<j}\big\lvert e^{i\varphi_i}-e^{i\varphi_j}\big\rvert^2\ \prod_j\big(2\cos\tfrac{\varphi_j}2\big)^{2(N-k)}\ Z_N^{\mathrm{BGW}}(a_1,\dots,a_k,0,\dots,0).\tag{9.4}$$

**Exponents.** Since $h=\beta(1+V)$ is normal and $\int\mu_k(dX)\,X\,e_h(X)=h^\dagger\Phi(hh^\dagger)$ with $\Phi$ Hermitian,
$\langle\operatorname{Re}\operatorname{Tr}VX\rangle=\langle\operatorname{Re}\operatorname{Tr}X\rangle$ in the joint measure, hence $t\partial_t\ln\mathcal Z_{N,k}=4Nt\,\langle\operatorname{Re}\operatorname{Tr}X\rangle$ and

$$\boxed{\ \Gamma_k=\sigma_H^2k\Big(1-\frac k{2N}\Big)+\frac D{4N}\,t\,\partial_t\ln\mathcal Z_{N,k}(t),\qquad\gamma_k=\Gamma_k-\Gamma_{k-1}\ }\tag{9.5}$$

This is the analogue of Grabsch's (3).

* $k=1$: $Z_N^{\mathrm{BGW}}$ with a rank-one source is ${}_0F_1(;N;N^2a^2)$, and $\cos^2(\varphi/2)$ is Beta$(N-\tfrac12,\tfrac12)$ distributed
  under the weight $(2\cos\tfrac\varphi2)^{2N-2}d\varphi$. So $\mathcal Z_{N,1}={}_1F_2(N-\tfrac12;N,N;4N^2t^2)$: the formula of §8 is now
  derived, not fitted.
* $k=N$: $\mathcal Z_{N,N}=\int dU\,dV\,e^{2Nt\operatorname{Re}\operatorname{Tr}(U+VU)}=Z_{\mathrm{BGW}}(t)^2$, with $Z_{\mathrm{BGW}}=\det[I_{i-j}(2Nt)]$.
* Schur form (from the $H$-integral): $\mathcal Z_{N,k}=\sum_{\ell(\kappa)\le k}(Nt)^{2\lvert\kappa\rvert}\langle s_\kappa(H^2)\rangle/([N]_\kappa^3h_\kappa)$, with $\langle\cdot\rangle$ the Laguerre
  average, $\langle s_\mu(H)\rangle=s_\mu(1_k)[2N-k]_\mu$. This is the form checked against the $k=2$ series. A matrix-argument
  ${}_1F_2$ with scalar parameters does **not** fit $k=2$.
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

**What this derivation assumes.** (i) The stationary law (9.1) at $k=N-1$ (status in §9.3). (ii) The
Brezin–Gross formula with a macroscopic source and one zero eigenvalue, and the Coulomb-gas saddle
point. (iii) Asymptotic freeness of $U$ and $W$, which is standard. (iv) That $O(N)$ corrections to
$\ln\mathcal Z_{N,k}$ depend smoothly on $\kappa$, so that they contribute $O(1/N)$ to $\gamma_N$.

**Not done.** The strong-phase $\Phi$ in closed form; the coefficient $\kappa$ of $\gamma_N=\kappa/N$; the double-scaling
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
rather than from the vector flow. (For $\Xi=\xi_0I$, §10 does obtain $\gamma_N$ from a Brezin–Gross saddle,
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

## 12. Next steps

1. An algebraic proof of the lemma of §9.2 for $k\ge2$, and of the symmetry of $L_0$.
2. The $O(N)$ term of $\ln(Z_{\mathrm{BGW}}^2/\mathcal Z_{N,N-1})$: gives $\kappa$ in the gapless phase and the crossover at $\xi_0=D/2$.
   A determinantal form of (9.4) would help.
3. The full saddle of $\mathcal S$ in §10 for $\kappa<1$: the density of Lyapunov exponents for $\Xi=\xi_0I$.
4. Derive the closure identity of §11 (general $\Xi$).
5. Run $N=128$ for $\xi_0=0.4,\,0.5,\,0.6$ to compare with item 2.
6. Other classes. In AI, $U=U^T$ (COE-type BGW). In AII, $U$ is self-dual. The Lagrangian
   reduction should hold, with $\beta$-dependent Gibbs weights.

## 13. Related work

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
