# A Lyapunov phase transition in a flux preserving model of disordered transport

**Abstract.** We study a multichannel disordered wire in which isotropic random backscattering competes with coherent coupling between counterpropagating waves. With no coherent coupling, the transfer process has the unitary Dorokhov–Mello–Pereyra–Kumar (DMPK) Lyapunov spectrum. A coherent coupling selects preferred channel directions and prevents the radial equation from closing. We obtain the leading Lyapunov exponents and their overlaps with those directions in the limit of many channels. The limiting singular-value law of the coherent coupling determines a common Lyapunov edge. Isolated singular values above this edge produce separate exponents and finite projector overlaps. The threshold and overlap agree with those of the corresponding transition in multiplicative Brownian motion on unrestricted matrices, after matching the bulk law and the noise parameter. The derivation uses the stationary dynamics of a projected spectral measure.

## Introduction

The transmission eigenvalues of an \(N\)-channel wire can be expressed in terms of the positive radial coordinates \(x_1\geq\cdots\geq x_N\geq0\) of its transfer matrix. The transfer singular values are \(e^{\pm x_i}\), and the transmission eigenvalues are \(\mathcal T_i=\cosh^{-2}x_i\). In the DMPK description, successive weakly scattering slices give a diffusion of the radial coordinates as wire length increases. Isotropy in the channel basis allows their evolution to be treated separately from the transfer eigenvectors. In a long wire, the radial coordinates grow at rates given by the positive Lyapunov exponents [1,2].

We retain the isotropic random scattering of this description and add coherent backscattering. Such a term represents deterministic coupling of forward and backward waves in a flux normalized basis, as can occur in an envelope description near a Bragg resonance. Its singular values measure the strengths of the paired couplings. A direction with unusually strong coherent coupling can compete with disorder, which continually redistributes the evolving subspace over the available channels. We ask when that direction acquires finite weight in a leading Lyapunov subspace and when its exponent separates from the rest.

## Transfer dynamics and main result

Write \(\Sigma=\operatorname{diag}(I_N,-I_N)\) for the signed flux form. In the unitary symmetry class, consider the Stratonovich equation
\[
dT=(S_N\,dL+\circ d\mathcal H)T,\qquad T(0)=I_{2N},
\quad
S_N=\begin{pmatrix}0&\Xi_N\\ \Xi_N^\dagger&0\end{pmatrix},
\quad
d\mathcal H=\begin{pmatrix}0&dB\\ dB^\dagger&0\end{pmatrix}.
\tag{1}
\]
Here \(L\) is length. The entries of \(B\) are independent circular complex Brownian motions, with
\[
\mathbb E[dB_{ij}\overline{dB}_{pq}]=c_N\delta_{ip}\delta_{jq}\,dL,
\qquad
\mathbb E[dB_{ij}dB_{pq}]=0,\qquad c_N=g/N,\qquad g>0.
\tag{2}
\]
We take the compact deterministic drift to be zero. The same results hold for a compact drift commuting with \(S_N\), since a unitary rotating frame then preserves the noise law and leaves \(S_N\) constant. Every generator in (1) anticommutes with \(\Sigma\) and is Hermitian. Consequently \(T^\dagger\Sigma T=\Sigma\), and the Lyapunov spectrum is paired. In the following, \(\gamma_{N,j}\) are the exponents on the nonnegative side, ordered from largest to smallest.

For \(\Xi_N=0\), the radial generator is the \(\beta=2\) DMPK generator. For instance, in \(\lambda_i=\sinh^2 x_i\), it is
\[
\mathcal L_{\rm rad}
=\frac{c_N}{J_\lambda}\sum_i
\partial_{\lambda_i}\bigl[J_\lambda\lambda_i(1+\lambda_i)\partial_{\lambda_i}\bigr],
\qquad
J_\lambda=\prod_{i<j}|\lambda_i-\lambda_j|^2 .
\tag{3}
\]
The scale in (3) corresponds to (2). We recover the resulting exponents directly from volume growth below. For general \(\Xi_N\), the deterministic term in (1) preserves flux but breaks the independent unitary invariance of the two channel sectors. The radial drift then depends on the singular vectors. We follow the image of a fixed \(k\)-plane instead.

Assume \(\sup_N\|\Xi_N\|_{\rm op}<\infty\), that the empirical singular-value law converges weakly to \(\mu\), and that there are \(r\) separated upper singular outliers with limits \(\xi_1\geq\cdots\geq\xi_r>b\). Here \(\nu=\mu_{\rm sym}\) is the symmetrization of \(\mu\) and \(b=\sup\operatorname{supp}\nu\). Assume that every remaining singular value lies within a vanishing distance of \(\operatorname{supp}\mu\). The finite set of outlier limits is counted with multiplicity, and \(\xi_j=b\) for \(j>r\). In particular, \(\Xi_N\) can have full rank. Define
\[
G_\nu(z)=\int\frac{\nu(ds)}{z-s},\quad z>b,\qquad
a_*=
\begin{cases}
G_\nu^{-1}(2/g),&G_\nu(b^+)>2/g,\\
b,&G_\nu(b^+)\leq 2/g .
\end{cases}
\tag{4}
\]
The inverse is taken above \(b\). The stationary limit in \(L\) is taken at each finite \(N\) before the limit \(N\to\infty\).

**Leading exponents.** For fixed \(j\),
\[
\boxed{\displaystyle
\lim_{N\to\infty}\gamma_{N,j}=\frac g2+\max\{a_*,\xi_j\}.}
\tag{5}
\]
An isolated singular value \(\xi_i\) produces an outlier precisely when \(g<g_{c,i}=2/G_\nu(\xi_i)\). The limiting upper edge of the remaining exponents, after the finitely many separated exponents have been removed, is \(g/2+a_*\). At \(\Xi_N=0\), (5) gives \(\gamma_{N,j}\to g\), in agreement with the unitary DMPK value \(c_N(N-j+1/2)\) derived below.

**Overlap with the stationary subspace.** Let \(u_{N,i}\) be the positive eigenvector of \(S_N\) corresponding to a simple limiting outlier \(\xi_i\). If \(\Xi_N v_i=s_i\ell_i\) and \(\Xi_N^\dagger\ell_i=s_i v_i\) are the singular-vector equations, then \(u_{N,i}=(\ell_i,v_i)^{\mathsf T}/\sqrt 2\). Write \(P_k\) for the stationary Euclidean projector onto the evolving isotropic \(k\)-plane. For fixed \(k\),
\[
\boxed{\displaystyle
u_{N,i}^\dagger P_k u_{N,i}
\ \xrightarrow{\mathbb P}\
\begin{cases}
1-g/g_{c,i},&i\leq k,\quad g<g_{c,i},\\
0,&\text{otherwise}.
\end{cases}}
\tag{6}
\]
Boundedness also gives convergence of the mean. For an outlier of multiplicity \(d\), the total overlap with its eigenspace converges to the same weight multiplied by the number of its directions selected by the frame. When a repeated outlier straddles the rank cutoff, the selected subspace inside the outlier eigenspace need not be unique.

## Projector and volume evolution

Choose a rank-\(k\) orthonormal frame \(W_0\) with \(W_0^\dagger\Sigma W_0=0\). For \(Y=TW_0\), define the orthogonal projector and the Euclidean \(k\)-volume by
\[
P=Y(Y^\dagger Y)^{-1}Y^\dagger,\qquad
\mathcal V_k=\det(Y^\dagger Y)^{1/2}.
\tag{7}
\]
Flux conservation implies \(P\Sigma P=0\). Writing \(Q=I_{2N}-P\), the Stratonovich chain rule gives
\[
dP=(QS_NP+PS_NQ)\,dL+Q\circ d\mathcal H\,P+P\circ d\mathcal H\,Q,
\qquad
d\log\mathcal V_k=\operatorname{Tr}(S_NP)\,dL+\operatorname{Tr}(P\circ d\mathcal H).
\tag{8}
\]
For example, differentiating \(Y(Y^\dagger Y)^{-1}Y^\dagger\) in the direction \(dY=XY\) gives \(XP+PX^\dagger-P(X+X^\dagger)P\). Differentiating the log determinant gives the second equation.

For a deterministic matrix \(D\) held fixed in a quadratic variation, the covariance in (2) gives
\[
\frac{\mathbb E[d\mathcal H D d\mathcal H]}{dL}
=c_N\operatorname{diag}\bigl(\operatorname{Tr}D_{--}\,I_N,
                              \operatorname{Tr}D_{++}\,I_N\bigr).
\tag{9}
\]
Both diagonal blocks of an isotropic rank-\(k\) projector have trace \(k/2\). The Itô equations are therefore
\[
\begin{aligned}
dP&=\left(QS_NP+PS_NQ+c_N(kI_{2N}/2-NP)\right)dL
     +Q\,d\mathcal H\,P+P\,d\mathcal H\,Q,\\
d\log\mathcal V_k
&=\left(\operatorname{Tr}(S_NP)+c_N k(N-k/2)\right)dL
  +\operatorname{Tr}(P\,d\mathcal H).
\end{aligned}
\tag{10}
\]
In the second line the correction is \(\mathbb E\operatorname{Tr}(P\,d\mathcal H\,Q\,d\mathcal H)/dL\). For the first line one may lift \(P=WW^\dagger\) to an orthonormal frame, with horizontal martingale and drift
\[
dW=QS_NW\,dL-\tfrac12 c_N(N-k/2)W\,dL+Q\,d\mathcal H\,W.
\tag{11}
\]
Equation (9) gives \(dW^\dagger dW=c_N(N-k/2)I_k\,dL\), so the last two terms of (11) preserve orthonormality. Applying Itô’s rule to \(WW^\dagger\) gives (10), whose drift and noise preserve isotropy by (8).

The noise fields span the tangent space of the isotropic Grassmannian. At the frame \(w_i=(e_i,e_i)^{\mathsf T}/\sqrt2\), the rows of the two off-diagonal blocks outside the occupied channels give independent variations into the unoccupied directions of either sector. The anti-Hermitian part of the occupied \(k\times k\) block of \(dB\) gives the relative rotation of the occupied directions. These variations exhaust the horizontal tangent space. Independent unitary rotations of the sectors then give the same spanning property at every point. This makes the projector diffusion elliptic on a compact connected manifold, so its stationary law \(\pi_{N,k}\) is unique. Its diffusion tensor generally differs from the one for Brownian motion in the induced Frobenius metric. In particular, the tangent variances of the two kinds of variations just described differ by a factor of two when expressed in orthonormal horizontal coordinates.

The martingale in (10) has bounded quadratic variation per unit length at fixed \(N\), so it gives zero in the growth rate. The stationary volume formula is
\[
\Gamma_{N,k}:=\sum_{j=1}^k\gamma_{N,j}
=c_N k(N-k/2)+\mathbb E_{\pi_{N,k}}\operatorname{Tr}(S_NP).
\tag{12}
\]
One may identify the volume growth with the top exponent sum by taking \(W_0\) Haar on isotropic frames independently of the noise. For any transfer matrix, its top right singular \(k\)-plane can be chosen isotropic by the flux preserving polar decomposition. The volume is bounded above by the top singular-value product and below by that product times the modulus of the initial overlap determinant with this plane. Under Haar initialization the overlap law is the same for every such plane and its log has finite expectation. Thus the normalized expected log volume and the normalized expected log top singular-value product have the same long-wire limit. The multiplicative ergodic theorem in its integrable exterior-power form identifies the latter with the sum in (12). The stationary expectation on the right follows by ergodicity. At \(S_N=0\), successive differences give \(\gamma_{N,j}=c_N(N-j+1/2)\), the equally spaced unitary DMPK result in our normalization.

## Large-channel dynamics of the projected spectral measure

Let \(E_{S_N}(ds)\) be the spectral projection measure of \(S_N\), whose empirical eigenvalue law is \(\nu_N\). Use the lift (11) and define the \(k\times k\) positive matrix measure
\[
M_N(ds)=W^\dagger E_{S_N}(ds)W,\qquad
F_N(f)=\int f(s)M_N(ds),\qquad
H_N=gI_k/2+F_N(s).
\tag{13}
\]
Its total mass is \(I_k\). The coherent contribution to (12) is \(\operatorname{Tr}F_N(s)\).

For bounded real continuous \(f\), Itô’s formula applied to \(W^\dagger f(S_N)W\) yields
\[
dF_N(f)
=\left(2F_N(sf)-\{H_N,F_N(f)\}
       +g\int f\,d\nu_N\,I_k+O(c_N)\right)dL+d\mathcal M_{N,f}.
\tag{14}
\]
Here \(\{A,B\}=AB+BA\). To obtain the source, apply (9) to \(Q f(S_N)Q\). The two diagonal blocks of \(f(S_N)\) have equal trace \(N\int f\,d\nu_N\). This follows by using the singular-vector bases, in which each channel pair has eigenvalues \(\pm s_i\) and equal weight in each sector. Replacing \(Q f(S_N)Q\) by \(f(S_N)\) changes each block trace by \(O(k\|f\|_\infty)\), since the difference consists of terms containing \(P\). The drift from the frame normalization contributes \(-gF_N(f)+O(c_N)\), and the stretching term gives \(2F_N(sf)-\{F_N(s),F_N(f)\}\). Every martingale entry is a finite sum of bilinear forms in \(d\mathcal H\) between vectors of bounded norm. Its quadratic variation is \(O(c_N)dL\) for fixed \(k\).

The estimate in (14) gives convergence to a deterministic flow on matrix measures. More explicitly, all spectra lie in a common compact interval and \(M_N\) has fixed total mass. A countable dense set of polynomial test functions metrizes weak convergence there. For each test function the drift is bounded and the martingale tends uniformly to zero in probability on bounded length intervals, by its quadratic variation bound. Subsequence limits therefore satisfy the integral form of (14) for all continuous test functions. The resulting equation is locally Lipschitz in total variation on bounded sets of matrix measures. Its variation-of-constants formula also gives uniqueness for weak solutions, since it expresses the evolving measure in terms of its initial measure and the continuous matrix \(H\). Thus every limit obeys
\[
\dot M(ds)=\{sI_k-H,M(ds)\}+g\,\nu(ds)I_k,\qquad
H=gI_k/2+\int s\,M(ds).
\tag{15}
\]
Positivity and the constraint \(\int M=I_k\) are preserved. For stationary initial laws of \(P\), one can choose the initial basis of \(W\) uniformly in each plane. The dynamics of the lift are equivariant under constant right-unitary changes of basis, so the frame law is then stationary as well. It follows that subsequential limits of the stationary laws of \(M_N\) are invariant under (15).

## Equilibria of the limiting flow

Write \(M(ds)=R(s)\nu(ds)+M_\perp(ds)\) for the decomposition into its absolutely continuous and singular parts relative to \(\nu\). After any fixed positive length, the source in (15) gives \(R(s)\geq a I_k\) for a uniform \(a>0\), since the support and \(H\) are bounded. The functional
\[
\mathcal F(M)=\operatorname{Tr}\int s\,M(ds)
+\frac g2\int\log\det R(s)\,\nu(ds)
\tag{16}
\]
is finite at such times. Indeed, the lower bound on \(R\) controls the negative part and its fixed integrated trace controls the positive part.

To differentiate, subtract \(H\) from the first variation of \(\mathcal F\), which leaves the derivative unchanged by conservation of the total mass. Set \(D(s)=sI_k-H\) and \(U(s)=D(s)+(g/2)R(s)^{-1}\). The bulk equation is \(\dot R=\{U,R\}\) and the singular equation is \(\dot M_\perp=\{D,M_\perp\}\). Thus
\[
\dot{\mathcal F}
=2\int\operatorname{Tr}\bigl(U(s)R(s)U(s)\bigr)\nu(ds)
 +2\int\operatorname{Tr}\bigl(D(s)M_\perp(ds)D(s)\bigr)\geq0.
\tag{17}
\]
Differentiation under the integral is justified after positive time by the uniform lower bound on \(R\), bounded \(D\), and the integrability of \(\operatorname{Tr}R\). For an invariant law, \(\mathcal F\) has the same distribution at every length. Equations (16) and (17) then imply that both terms in (17) vanish almost surely, and hence that the law is supported on equilibria.

In an eigenbasis of \(H\), the bulk density in the direction with eigenvalue \(h\) is \(g/[2(h-s)]\). The singular part in this direction can be supported only at \(s=h\). Positivity requires \(h\geq b\), and normalization gives
\[
1=\frac g2 G_\nu(h)+w_h,\qquad w_h\geq0 ,
\tag{18}
\]
with the right limit used at \(h=b\). In particular, \(h\geq a_*\). If \(h>a_*\), the mass \(w_h\) is strictly positive and \(h\) must be one of the separated positive outliers of \(S_N\). The multiplicity of this eigenvalue in \(H\) cannot exceed the multiplicity of the corresponding separated outlier. To see this, isolate the outlier by an interval disjoint from the rest of the spectrum. The mass of \(M_N\) on that interval has rank at most the number of outlier eigenvectors. The rank bound persists under convergence. Equation (18) therefore bounds the ordered eigenvalues of \(H\) componentwise by \(\max(a_*,\xi_j)\). It also implies that stationary overlap with each negative outlier eigenspace of \(S_N\) tends to zero.

## Selection of the occupied outliers

The limiting equation can have equilibria in which an available outlier has zero overlap. We show how finite-\(N\) stationarity selects the largest outliers. Let \(m=\min(k,\#\{i:\xi_i>a_*\})\). The equilibrium bound already determines all \(k\) rates if \(m=0\). Otherwise, let \(E\) have as columns the \(m\) leading positive outlier eigenvectors of \(S_N\). Write
\[
S_NE=E\Lambda_N,\qquad
Q_E=E^\dagger P E,\qquad
U_E=E^\dagger W,\qquad
C=W^\dagger S_NW .
\]
For \(\eta>0\), set \(A_\eta=(Q_E+\eta I_m)^{-1}\), \(T_\eta=\operatorname{Tr}A_\eta\), and \(V_\eta=U_E^\dagger A_\eta U_E\). The eigenvalues of \(V_\eta\) lie in \([0,1]\) and its rank is at most \(m\). The stationary drift of \(\log\det(Q_E+\eta I_m)\) has mean zero. Its terms from the linear and quadratic deterministic drift in (10), including the damping \(-gQ_E\), are
\[
2\operatorname{Tr}[\Lambda_N(I_m-\eta A_\eta)]
 -2\operatorname{Tr}(V_\eta H_N).
\tag{19}
\]
Indeed, the linear drift is \(\{\Lambda_N,Q_E\}-gQ_E\), and the quadratic term is \(-2U_E C U_E^\dagger\). The remaining terms are the injection \(c_N kT_\eta/2\) and the quadratic variation correction of the log determinant.

For the covariance calculation, diagonalize \(Q_E\) by rotating the columns of \(E\) within their selected span. Denote its eigenvalues by \(q_i\), and choose the frame basis so that \(e_i^\dagger w_j=\sqrt{q_i}\delta_{ij}\). Put \(h_i=e_i^\dagger\Sigma w_i\). The noise in \((Q_E)_{ij}\) is the sum \(a_i^\dagger d\mathcal H\,v_j+v_i^\dagger d\mathcal H\,a_j\), with \(v_i=Pe_i\) and \(a_i=(I-P)e_i\). The contraction identity for any four vectors is
\[
\frac{\mathbb E[(a^\dagger d\mathcal H b)(u^\dagger d\mathcal H v)]}{dL}
=\frac{c_N}{2}\bigl[(a^\dagger v)(u^\dagger b)
                    -(a^\dagger\Sigma v)(u^\dagger\Sigma b)\bigr].
\]
Using \(a_i^\dagger v_j=0\) and \(v_i^\dagger\Sigma v_j=0\), it gives
\[
\frac{d[(Q_E)_{ij},\overline{(Q_E)_{ij}}]}{dL}
=\frac{c_N}{2}(q_i+q_j-2q_iq_j)
-c_N\sqrt{q_iq_j}\operatorname{Re}(h_i h_j).
\tag{20}
\]
The log determinant correction is minus one half of the sum of (20) divided by \((q_i+\eta)(q_j+\eta)\). Using \(\sum_i q_i/(q_i+\eta)=m-\eta T_\eta\) and \(k\geq m\), the injection plus this correction is bounded below by
\[
\frac{c_N\eta}{2}T_\eta^2-\frac{c_N}{2}T_\eta\sum_i|h_i|^2.
\tag{21}
\]
For the last term one uses Cauchy–Schwarz and \(q_i/(q_i+\eta)\leq1\).

The span of \(\Sigma E\) consists of the paired negative outlier directions. From the equilibrium classification,
\[
\delta_N=\mathbb E_{\pi_{N,k}}\operatorname{Tr}(E^\dagger\Sigma P\Sigma E)
\longrightarrow0 .
\]
In particular, \(\mathbb E\sum_i |h_i|^2\leq\delta_N\). Choose \(\eta=c_N\epsilon_N\) with \(\epsilon_N\to0\) and \(\delta_N/\epsilon_N\to0\), for example \(\epsilon_N=\sqrt{\delta_N}+\sqrt{c_N}\). Since \(T_\eta\leq m/\eta\), the mean of the negative bound in (21) tends to zero. The term (19) is uniformly bounded. Stationarity and the positive bound in (21) give
\(\mathbb E(\eta T_\eta)^2=O(\eta/c_N)\to0\).
In particular \(\operatorname{Tr}V_\eta=m-\eta T_\eta\to m\) in mean. By the eigenvalue variational principle, \(\operatorname{Tr}(V_\eta H_N)\) is at most the sum of the \(m\) largest eigenvalues of \(H_N\), up to an error bounded by \(\|H_N\|_{\rm op}\eta T_\eta\). Substitution in the stationary drift then yields
\[
\liminf_{N\to\infty}\mathbb E_{\pi_{N,k}}\sum_{i=1}^m\lambda_i(H_N)
\geq\sum_{i=1}^m\xi_i .
\tag{22}
\]
The equilibrium upper bound forces equality, and each ordered eigenvalue saturates its bound. The other \(k-m\) eigenvalues converge to \(a_*\). This selection argument uses the finite-\(N\) source and noise before passing to the limiting flow.

From (12) and (13), \(\Gamma_{N,k}=\mathbb E\operatorname{Tr}H_N+gk/2-gk^2/(2N)\), since \(\operatorname{Tr}H_N=gk/2+\operatorname{Tr}F_N(s)\) while the noise term in (12) is \(gk-gk^2/(2N)\). We obtain \(\lim_{N\to\infty}\Gamma_{N,k}=\sum_{j=1}^k\bigl[g/2+\max(a_*,\xi_j)\bigr]\), and (5) follows by taking successive differences. For a simple isolated outlier the projected spectral mass at that outlier is obtained by integrating over a separating interval. Its trace is precisely \(u_{N,i}^\dagger P_k u_{N,i}\). By (18) the limit has weight \(1-(g/2)G_\nu(\xi_i)\) in each occupied eigenvector of \(H\) at that outlier, and zero weight if the outlier is unoccupied. This proves (6) and its multiplicity extension.

## Discussion

**Relation to the Lyapunov transition for multiplicative Brownian motion.** Feng and Chalker [3] obtain \(\gamma_j=\sigma_H^2-D/2+v(\mu,2/D,\xi_j)\) at fixed \(j\), where \(v\) is the branch parameter of the Guionnet–Husson spherical integral [4]. For the transport model the dictionary is \(\mu\mapsto\nu\), \(D\mapsto g\), and \(\xi_j\mapsto\lim\sigma_j(\Xi_N)\). Its leading exponents are \(g/2+v(\nu,2/g,\xi_j)\). The leading gaps and the overlaps therefore agree under this identification. The absolute exponents also agree for the choice \(\sigma_H^2=D\), that is \(\sigma_A=0\), in [3]. This is the natural match, since the disorder generator \(d\mathcal H\) here is purely Hermitian and contains no rotational part. The mechanism at large \(N\) is the same competition between coherent growth and disorder induced mixing. In [3] the branch follows from a finite-dimensional Gibbs stationary law and its spherical integral. Here it follows from the deterministic equation for the projected spectral measure and the stationary selection estimate.

**Zero bulk and finite-rank coupling.** For \(\nu=\delta_0\), one has \(a_*=g/2\) and \(g_{c,i}=2\xi_i\). Equations (5) and (6) reduce to \(g/2+\max(g/2,\xi_i)\) and \(1-g/(2\xi_i)\) for a selected spike. With a nonzero bulk, the resolvent \(G_\nu\) replaces the inverse spike strength. As \(g\) decreases, the strongest spikes separate first. For an isolated spike above \(b\), the overlap vanishes continuously as \(g\uparrow g_{c,i}\), while the limiting exponent has a kink there. If \(G_\nu(b^+)<2/g\), the limiting edge is pinned at \(b\) and a frame direction at that edge has singular spectral mass \(1-(g/2)G_\nu(b^+)\) at the endpoint.

**Transport interpretation.** A supercritical spike creates a direction whose transmission decays faster than that associated with the upper edge of the unselected Lyapunov exponents. The transition discussed here is at the largest positive exponents. In a localized wire the conductance at long length is governed by the smallest positive exponent. Equations (5) and (6) concern fixed \(k\) and give the locations and overlaps of leading outliers. The finite-\(N\) rounding, critical fluctuations, and the behavior of the smallest positive exponent require different limits.

## References

1. O. N. Dorokhov, *Transmission coefficient and the localization length of an electron in N bound disordered chains*, JETP Lett. **36**, 318 (1982).
2. P. A. Mello, P. Pereyra, and N. Kumar, *Macroscopic approach to multichannel disordered conductors*, Ann. Phys. **181**, 290–317 (1988). [DOI](https://doi.org/10.1016/0003-4916%2888%2990169-8)
3. W. Feng and J. T. Chalker, *Random matrix products with phase transitions in the Lyapunov exponent spectrum*, manuscript dated December 17, 2026, Eqs. (9)–(11), (27)–(34).
4. A. Guionnet and J. Husson, *Asymptotics of \(k\) dimensional spherical integrals and applications*, ALEA **19**, 769–797 (2022). [arXiv:2101.01983](https://arxiv.org/abs/2101.01983)
5. R. A. Römer and H. Schulz-Baldes, *The random phase property and the Lyapunov spectrum for disordered multi-channel systems*, J. Stat. Phys. **140**, 122–153 (2010). [arXiv:0910.5808](https://arxiv.org/abs/0910.5808)
