# A Lyapunov phase transition in a flux preserving model of disordered transport

**Abstract.** We study a multichannel disordered wire in which isotropic random scattering competes with coherent coupling between counterpropagating waves. Random scattering has a backward part, of strength \(\sigma_H^2\), and a forward part, of strength \(\sigma_A^2\). With no coherent coupling the transfer process has the unitary Dorokhov–Mello–Pereyra–Kumar (DMPK) Lyapunov spectrum, which does not depend on \(\sigma_A\). A coherent coupling selects preferred channel directions and prevents the radial equation from closing. In the limit of many channels we obtain the leading Lyapunov exponents and their overlaps with those directions. The results are the same as for the Lyapunov transition of multiplicative Brownian motion on unrestricted matrices, with the drift spectrum replaced by the symmetrized singular-value law of the coupling and with the same noise parameters \(\sigma_H^2\) and \(\sigma_A^2\). The proof does not use a stationary Gibbs measure, which is not available here. It uses a large-\(N\) equation for the spectral content of the evolving subspace. This equation is a matrix version of Kingman's selection–mutation model.

## 1. Introduction

The transmission eigenvalues of an \(N\)-channel wire can be expressed in terms of the positive radial coordinates \(x_1\geq\cdots\geq x_N\geq0\) of its transfer matrix. The transfer singular values are \(e^{\pm x_i}\), and the transmission eigenvalues are \(\mathcal T_i=\cosh^{-2}x_i\). In the DMPK description, successive weakly scattering slices give a diffusion of the radial coordinates as wire length increases. Isotropy in the channel basis allows their evolution to be treated separately from the transfer eigenvectors. In a long wire, the radial coordinates grow at rates given by the positive Lyapunov exponents [1,2,3].

We retain the isotropic random scattering of this description and add coherent backscattering. Such a term represents deterministic coupling of forward and backward waves in a flux normalized basis, as occurs in an envelope description near a Bragg resonance (Section 2.4). Its singular values measure the strengths of the paired couplings. A direction with unusually strong coherent coupling can compete with disorder, which continually redistributes the evolving subspace over the available channels. We ask when that direction acquires finite weight in a leading Lyapunov subspace and when its exponent separates from the rest.

## 2. Model and main result

### 2.1 Transfer dynamics

Write \(\Sigma=\operatorname{diag}(I_N,-I_N)\) for the signed flux form. In the unitary symmetry class, consider the Stratonovich equation
\[
dT=(S_N\,dL+\circ dX)T,\qquad T(0)=I_{2N},\qquad dX=d\mathcal H+d\mathcal A,
\tag{2.1}
\]
\[
S_N=\begin{pmatrix}0&\Xi_N\\ \Xi_N^\dagger&0\end{pmatrix},
\qquad
d\mathcal H=\begin{pmatrix}0&dB\\ dB^\dagger&0\end{pmatrix},
\qquad
d\mathcal A=\begin{pmatrix}d\alpha&0\\ 0&d\beta\end{pmatrix}.
\]
Here \(L\) is length.

- **Backscattering.** The entries of \(B\) are independent circular complex Brownian motions with
\[
\mathbb E[dB_{ij}\overline{dB}_{pq}]=\frac{\sigma_H^2}{N}\delta_{ip}\delta_{jq}\,dL,
\qquad \mathbb E[dB_{ij}dB_{pq}]=0 .
\tag{2.2}
\]
- **Forward scattering.** \(d\alpha\) and \(d\beta\) are independent anti-Hermitian Brownian motions, independent of \(B\), with
\[
\mathbb E[d\alpha_{ij}\,d\alpha_{pq}]=-\frac{\sigma_A^2}{N}\delta_{iq}\delta_{jp}\,dL,
\tag{2.3}
\]
and the same for \(d\beta\). This is the normalization of the rotational noise \(dK\) in the multiplicative Brownian motion (MBM) model of Ref. [4].

We write \(D=\sigma_H^2+\sigma_A^2\) and assume \(D>0\). The Hermitian generators \(S_N\) and \(d\mathcal H\) anticommute with \(\Sigma\), and the anti-Hermitian generator \(d\mathcal A\) commutes with it. Hence \(T^\dagger\Sigma T=\Sigma\), and the Lyapunov spectrum is paired. Below, \(\gamma_{N,j}\) are the exponents on the nonnegative side, ordered from largest to smallest.

**Isotropy.** The law of \((d\mathcal H,d\mathcal A)\) is invariant under conjugation by \(\operatorname{diag}(U,V)\) with independent \(U,V\in U(N)\). This is the DMPK isotropy assumption. It allows \(d\alpha\) and \(d\beta\) to be correlated only through their traces, which changes the equations below by \(O(1/N)\). So taking them independent loses nothing at large \(N\). We also take the compact deterministic drift to be zero. The same results hold for a compact drift commuting with \(S_N\), since a unitary rotating frame then preserves the noise law and leaves \(S_N\) constant.

### 2.2 Assumptions on the coherent coupling

Assume \(\sup_N\|\Xi_N\|_{\rm op}<\infty\), that the empirical singular-value law converges weakly to \(\mu\), and that there are \(r\) separated upper singular outliers with limits \(\xi_1\geq\cdots\geq\xi_r>b\). Here \(\nu=\mu_{\rm sym}\) is the symmetrization of \(\mu\), which is the limiting eigenvalue law of \(S_N\), and \(b=\sup\operatorname{supp}\nu\). Every remaining singular value lies within a vanishing distance of \(\operatorname{supp}\mu\). The outlier limits are counted with multiplicity, and \(\xi_j=b\) for \(j>r\). In particular \(\Xi_N\) can have full rank. Define
\[
G_\nu(z)=\int\frac{\nu(ds)}{z-s},\quad z>b,\qquad
a_*=
\begin{cases}
G_\nu^{-1}(2/D),&G_\nu(b^+)>2/D,\\
b,&G_\nu(b^+)\leq 2/D ,
\end{cases}
\qquad
D_{c,i}=\frac{2}{G_\nu(\xi_i)} .
\tag{2.4}
\]
The inverse is taken above \(b\). The stationary limit in \(L\) is taken at each finite \(N\) before the limit \(N\to\infty\).

### 2.3 Main result

**Leading exponents.** For fixed \(j\),
\[
\boxed{\displaystyle
\lim_{N\to\infty}\gamma_{N,j}=\sigma_H^2-\frac D2+\max\{a_*,\xi_j\}.}
\tag{2.5}
\]
An isolated singular value \(\xi_i\) produces a separated exponent precisely when \(D<D_{c,i}\). The remaining exponents have limiting upper edge \(\sigma_H^2-D/2+a_*\).

**Overlap with the stationary subspace.** Let \(u_{N,i}\) be the positive eigenvector of \(S_N\) for a simple limiting outlier \(\xi_i\). If \(\Xi_Nv_i=s_i\ell_i\) and \(\Xi_N^\dagger\ell_i=s_iv_i\), then \(u_{N,i}=(\ell_i,v_i)^{\mathsf T}/\sqrt2\). Write \(P_k\) for the stationary Euclidean projector onto the evolving isotropic \(k\)-plane (Section 4). For fixed \(k\),
\[
\boxed{\displaystyle
u_{N,i}^\dagger P_k u_{N,i}
\ \xrightarrow{\mathbb P}\
\begin{cases}
1-D/D_{c,i},&i\leq k,\quad D<D_{c,i},\\
0,&\text{otherwise}.
\end{cases}}
\tag{2.6}
\]
Boundedness also gives convergence of the mean. For an outlier of multiplicity \(d\), the total overlap with its eigenspace converges to the same weight multiplied by the number of its directions selected by the frame. When a repeated outlier straddles the rank cutoff, the selected subspace inside the outlier eigenspace need not be unique.

### 2.4 Remarks

1. **No coherent coupling.** For \(\Xi_N=0\), \(\nu=\delta_0\) and \(a_*=D/2\). So (2.5) gives \(\gamma_{N,j}\to\sigma_H^2\). The exact finite-\(N\) result (4.4) is \(\gamma_{N,j}=(\sigma_H^2/N)(N-j+\tfrac12)\). This is the unitary DMPK spectrum. In the DMPK normalization, where \(x_n\) grows at rate \((2n-1)/(2N\ell)\), one has \(\sigma_H^2=1/\ell\). Forward scattering drops out, as is standard in DMPK theory.

2. **Relation to the MBM transition [4].** Ref. [4] obtains, at fixed \(j\),
\[
\gamma_j=\sigma_H^2-\frac D2+\max\{G_\mu^{-1}(2/D),\xi_j\}
\]
for \(dB=SB\,dt+(\sigma_H dH+\sigma_A dK)\circ B\), with the edge convention of (2.4). Equation (2.5) is the same formula with the drift eigenvalue law replaced by \(\nu\), the eigenvalue law of \(S_N\), and with the same \(\sigma_H^2\), \(\sigma_A^2\) and \(D\). The overlap (2.6) is also the same. Even the finite-\(N\) spectra agree at zero drift. The unitary DMPK values \((\sigma_H^2/N)(N-j+\frac12)\) are the upper half of the MBM spectrum \(\sigma_H^2(2N-2j+1)/(2N)\) in dimension \(2N\). Section 5.3 explains why the large-\(N\) results agree even though the finite-\(N\) stationary laws differ.

3. **Role of forward scattering.** The noise \(d\mathcal A\) rotates channels within each direction of propagation. It does not change volumes, so by itself it produces no growth. It does misalign the evolving subspace from the singular vectors of \(\Xi_N\). So it lowers separated exponents by \(\sigma_A^2/2\) and raises the coupling needed for separation: the combination that competes with \(\xi_i\) is \(D=\sigma_H^2+\sigma_A^2\), not \(\sigma_H^2\). This is the role of \(\sigma_A\) in [4].

4. **Physical setting.** For \(\Xi_N=0\), (2.1) is the standard Brownian-motion form of the unitary DMPK problem [1–3]. The off-diagonal Hermitian part of a slice generator is backscattering, and the block-diagonal anti-Hermitian part is forward scattering and phase accumulation. A constant \(\Xi_N\) is coherent backscattering. The natural realization is a weak grating, or periodic corrugation, written into a disordered multimode waveguide. In coupled-mode theory [5], forward mode \(m\) couples to backward mode \(n\) with a phase \(e^{i(q-k_m-k_n)z}\) in the frame co-moving with the propagation phases. Phase-matched pairs give constant entries of \(\Xi_N\) and mismatched pairs average out. The rotating frame does not change the noise law, by isotropy. Since only a few pairs are usually phase matched, the finite-rank case is the generic physical one. The model assumes:
   - exact phase matching. A detuning adds a term proportional to \(i\Sigma\), which anticommutes with \(S_N\) and is not covered.
   - isotropic disorder, as in DMPK.
   - broken time-reversal symmetry, \(\beta=2\).

## 3. Strategy of the proof

The proof has the skeleton of [4]. The growth rate of a \(k\)-volume equals a stationary average over the evolving \(k\)-plane. In [4] the stationary law of the plane is a Gibbs measure, and the average is an HCIZ integral. Here the noise is not compatible with the gradient structure of the drift at finite \(N\) (Section 5.3), and no closed stationary law is available. Instead we pass to \(N=\infty\) before solving.

| Step | Statement | Finite \(N\) or \(N=\infty\) |
|---|---|---|
| 1 (§4) | Exact volume formula: \(\Gamma_{N,k}=\sigma_H^2k(1-\frac{k}{2N})+\mathbb E\operatorname{Tr}(S_NP)\). | finite \(N\), exact |
| 2 (§5) | The spectral content \(M_N\) of the plane obeys a deterministic equation up to \(O(1/N)\). Limits of stationary laws are invariant laws of the limiting equation. | \(N\to\infty\) |
| 3 (§6) | The equilibria of the limiting equation are explicit. They give the upper bound \(\lambda_j(H)\leq\max(a_*,\xi_j)\). | \(N=\infty\) |
| 4 (§7) | A free-fitness functional increases along the flow, so invariant laws are supported on equilibria. | \(N=\infty\) |
| 5 (§8) | Finite-\(N\) noise seeds every outlier, and an outlier above the current level invades. This gives the matching lower bound. | finite \(N\), then \(N\to\infty\) |
| 6 (§9) | Steps 1, 3 and 5 combine to give (2.5) and (2.6). | |

**The case \(k=1\) as a selection–mutation model.** For a single vector \(w\), the spectral content is the probability measure \(m(ds)=\langle w,E_{S_N}(ds)\,w\rangle\) on the spectrum of \(S_N\). The large-\(N\) equation of Step 2 becomes
\[
\dot m=2\bigl(s-\langle s\rangle_m\bigr)m+D(\nu-m).
\tag{3.1}
\]
This is Kingman's house-of-cards model [6]. Types are labelled by \(s\) and have fitness \(2s\), and mutation at rate \(D\) replaces a type by a fresh one drawn from \(\nu\). The top exponent is \(\gamma_1=\sigma_H^2-D/2+h\) with \(h=D/2+\langle s\rangle_m\). The rest of the proof follows from this picture:

- **Equilibria.** \(m=\frac D2\,\frac{\nu(ds)}{h-s}+w\,\delta_h\), with normalization \(1=\frac D2G_\nu(h)+w\). If \(w=0\) then \(h=a_*\). A condensate \(w>0\) can sit only at a type outside the bulk, which is an outlier \(\xi_i\), or at the edge \(b\). This is Kingman's condensation.
- **Why selection needs finite \(N\).** Outliers carry no \(\nu\)-mass, so (3.1) never produces them by mutation. Hence the outlier-free state \(h=a_*\) is stationary for (3.1) even when \(\xi_1>a_*\), although it is unstable: a small mass at \(\xi_1\) grows at rate \(2(\xi_1-h)\). At finite \(N\) the outliers receive mutation input of order \(1/N\), and Step 5 shows that this is enough to make the fittest outlier take over.

For general \(k\), \(m\) becomes a \(k\times k\) matrix measure. In the eigenbasis of the level matrix \(H\), each direction is an independent copy of the scalar problem, coupled to the others only through orthogonality: an outlier of multiplicity \(d\) can be occupied by at most \(d\) directions.

## 4. Step 1: exact volume formula

**Contraction rules.** For any fixed \(2N\times2N\) matrix \(Y\), (2.2) and (2.3) give
\[
\begin{aligned}
\mathbb E[d\mathcal H\,Y\,d\mathcal H]&=\frac{\sigma_H^2}{N}\operatorname{diag}\bigl(\operatorname{Tr}Y_{--}I_N,\ \operatorname{Tr}Y_{++}I_N\bigr)dL,\\
\mathbb E[d\mathcal A\,Y\,d\mathcal A]&=-\frac{\sigma_A^2}{N}\operatorname{diag}\bigl(\operatorname{Tr}Y_{++}I_N,\ \operatorname{Tr}Y_{--}I_N\bigr)dL,
\end{aligned}
\tag{4.1}
\]
and, for vectors \(a,b,u,v\),
\[
\begin{aligned}
\mathbb E[(a^\dagger d\mathcal H b)(u^\dagger d\mathcal H v)]&=\frac{\sigma_H^2}{2N}\bigl[(a^\dagger v)(u^\dagger b)-(a^\dagger\Sigma v)(u^\dagger\Sigma b)\bigr]dL,\\
\mathbb E[(a^\dagger d\mathcal A b)(u^\dagger d\mathcal A v)]&=-\frac{\sigma_A^2}{2N}\bigl[(a^\dagger v)(u^\dagger b)+(a^\dagger\Sigma v)(u^\dagger\Sigma b)\bigr]dL.
\end{aligned}
\tag{4.2}
\]

**Subspace and volume.** Choose a rank-\(k\) orthonormal frame \(W_0\) with \(W_0^\dagger\Sigma W_0=0\). Let \(Y=TW_0\), \(P=Y(Y^\dagger Y)^{-1}Y^\dagger\), \(Q=I_{2N}-P\) and \(\mathcal V_k=\det(Y^\dagger Y)^{1/2}\). Flux conservation keeps the plane isotropic: \(P\Sigma P=0\). Hence \(\operatorname{Tr}(\Sigma P)=0\), so the two diagonal blocks of \(P\) have equal trace \(k/2\).

The Stratonovich chain rule gives
\[
d\log\mathcal V_k=\tfrac12\operatorname{Tr}\bigl(P\circ(dX+dX^\dagger)\bigr)+\operatorname{Tr}(S_NP)\,dL
=\operatorname{Tr}(S_NP)\,dL+\operatorname{Tr}(P\circ d\mathcal H).
\]
Forward scattering drops out exactly, because \(e^{d\mathcal A}\) is unitary. The Itô correction is \(\mathbb E\operatorname{Tr}(P\,d\mathcal H\,Q\,d\mathcal H)\), which by (4.1) equals \((\sigma_H^2/N)k(N-k/2)\,dL\). The martingale \(\operatorname{Tr}(P\,d\mathcal H)\) has bounded quadratic variation per unit length and does not contribute to growth rates. Therefore
\[
\Gamma_{N,k}:=\sum_{j=1}^k\gamma_{N,j}=\sigma_H^2k\Bigl(1-\frac{k}{2N}\Bigr)+\mathbb E_{\pi_{N,k}}\operatorname{Tr}(S_NP),
\tag{4.3}
\]
where \(\pi_{N,k}\) is the stationary law of \(P\). At \(S_N=0\), successive differences give
\[
\gamma_{N,j}=\frac{\sigma_H^2}{N}\Bigl(N-j+\frac12\Bigr).
\tag{4.4}
\]

*Technical points.*

- *Uniqueness of \(\pi_{N,k}\).* The noise spans the tangent space of the isotropic Grassmannian. At the frame \(w_i=(e_i,e_i)^{\mathsf T}/\sqrt2\), the backscattering noise alone gives independent variations into the unoccupied directions of either sector and the relative rotations of the occupied directions. Forward scattering adds further directions. Isotropy transports the spanning property to every point. The diffusion is therefore elliptic on a compact connected manifold, and \(\pi_{N,k}\) is unique. If \(\sigma_H=0\), forward scattering alone is still elliptic, because \(U(N)\times U(N)\) acts transitively on isotropic \(k\)-planes.
- *Volume and exponents.* Take \(W_0\) Haar on isotropic frames, independent of the noise. The top right singular \(k\)-plane of any transfer matrix can be chosen isotropic, by the flux-preserving polar decomposition. The volume lies between the top singular-value product and that product times the modulus of the initial overlap determinant with this plane. Under Haar initialization the log of the overlap has a finite expectation, the same for every such plane. The multiplicative ergodic theorem, in its integrable exterior-power form, and ergodicity of \(P\) then give (4.3).

## 5. Step 2: the large-\(N\) equation for the projected spectral measure

### 5.1 Frame lift and the projected measure

Lift \(P=WW^\dagger\) to an orthonormal frame with horizontal martingale:
\[
dW=QS_NW\,dL-\frac{D}{2N}\Bigl(N-\frac k2\Bigr)W\,dL+Q\,dX\,W .
\tag{5.1}
\]
By (4.1), \(dW^\dagger dW=(D/N)(N-k/2)I_k\,dL\), so the second term keeps \(W\) orthonormal. Both noises contribute here, because both move the plane. Itô's rule for \(WW^\dagger\) gives the projector equation
\[
dP=\Bigl[QS_NP+PS_NQ+\frac DN\Bigl(\frac k2 I_{2N}-NP\Bigr)\Bigr]dL+(\text{martingale}).
\tag{5.2}
\]
Let \(E_{S_N}(ds)\) be the spectral projection measure of \(S_N\), with empirical eigenvalue law \(\nu_N\). Define the \(k\times k\) positive matrix measure, its moments and the *level matrix*
\[
M_N(ds)=W^\dagger E_{S_N}(ds)W,\qquad
F_N(f)=\int f(s)\,M_N(ds),\qquad
H_N=\frac D2I_k+F_N(s).
\tag{5.3}
\]
Its total mass is \(I_k\). The coherent term in (4.3) is \(\operatorname{Tr}(S_NP)=\operatorname{Tr}F_N(s)\).

### 5.2 The equation

For bounded continuous real \(f\), Itô's rule for \(W^\dagger f(S_N)W\) gives
\[
dF_N(f)=\Bigl(\underbrace{2F_N(sf)-\{F_N(s),F_N(f)\}}_{\text{stretching}}
\ \underbrace{-\,D\,F_N(f)}_{\text{renormalization}}
\ +\underbrace{D\textstyle\int f\,d\nu_N\,I_k}_{\text{injection}}+O(N^{-1})\Bigr)dL+d\mathcal M_{N,f}.
\tag{5.4}
\]
The three terms have the following origins:

- *Stretching* comes from the drift term \(QS_NW\).
- *Renormalization* is the frame term in (5.1).
- *Injection* is the noise carrying mass from \(Q\) into the plane. It is \(W^\dagger\,\mathbb E[dX^\dagger Qf(S_N)Q\,dX]\,W\). By (4.1) this involves only the block traces of \(Qf(S_N)Q\), for both noises. The two block traces of \(f(S_N)\) are equal to \(N\int f\,d\nu_N\): in the singular-vector bases, each channel pair carries eigenvalues \(\pm s_i\) with eigenvectors \((\ell_i,\pm v_i)/\sqrt2\), which have equal weight in the two sectors. Replacing \(Qf(S_N)Q\) by \(f(S_N)\) changes each block trace by \(O(k\|f\|_\infty)\). So both noises inject mass with the same profile \(\nu\), which is why only the sum \(D\) appears.

Each martingale entry is a finite sum of bilinear forms in \(dX\) between vectors of bounded norm, so \(d[\mathcal M_{N,f}]=O(1/N)\,dL\).

Writing \(H=\frac D2I_k+\int s\,M\), the limit of (5.4) is
\[
\boxed{\ \dot M(ds)=\{sI_k-H,\,M(ds)\}+D\,\nu(ds)\,I_k,\qquad H=\frac D2I_k+\int s\,M(ds).\ }
\tag{5.5}
\]
Positivity and \(\int M=I_k\) are preserved. For \(k=1\) this is (3.1).

*Technical points.*

- *Passage to the limit.* All spectra lie in a common compact interval, and a countable dense set of polynomials metrizes weak convergence of measures of fixed mass. For each test function the drift in (5.4) is bounded, and the martingale tends to zero uniformly in probability on bounded length intervals. Subsequential limits therefore satisfy the integral form of (5.5).
- *Uniqueness.* Equation (5.5) is locally Lipschitz in total variation. Its variation-of-constants form expresses \(M\) through its initial value and the continuous matrix \(H\), which gives uniqueness of weak solutions.
- *Stationarity.* If \(P\) starts from \(\pi_{N,k}\) and the basis of \(W\) is chosen uniformly in the plane, the frame law is stationary, since (5.1) is equivariant under constant right-unitary changes of basis. Subsequential limits of the stationary laws of \(M_N\) are therefore invariant laws of (5.5).

### 5.3 Why the finite-\(N\) diffusion mismatch disappears at large \(N\)

At finite \(N\) the stationary law of \(P\) is not a Gibbs measure. The drift \(QS_NP+PS_NQ\) is the gradient of \(\operatorname{Tr}(S_NP)\) in the Frobenius metric, but the noise is not a multiple of that metric. The plane \(P\) is orthogonal to its flux partner \(\Sigma P\Sigma\), the projector onto \(\Sigma W\), so the complement splits as
\[
Q=Q'+\Sigma P\Sigma,\qquad \operatorname{rank}Q'=2N-2k,\quad\operatorname{rank}\Sigma P\Sigma=k .
\]
Correspondingly, the tangent space of the isotropic Grassmannian, of real dimension \(4Nk-3k^2\), splits into two parts:

- variations into \(Q'\), of real dimension \(4k(N-k)\), where the noise is isotropic with equal variance per coordinate, exactly as in [4];
- variations into \(\Sigma P\Sigma\), the relative rotations of the occupied directions, of real dimension \(k^2\), where the variance per orthonormal coordinate is twice as large.

The anisotropic part is a fraction \(O(k/N)\) of the tangent space. It enters the projected dynamics only through the \(\Sigma P\Sigma\) part of \(Q\) in the injection term of (5.4). That part changes block traces by \(O(k)\), hence the drift by \(O(k/N)\). It is therefore absent from (5.5). The same computation for the MBM model of [4] gives (5.5) with \(\nu\) replaced by the drift eigenvalue law \(\mu\), for \(\beta=1\) and \(\beta=2\). Equation (5.5) is thus the common large-\(N\) description of both models. In [4] the Gibbs measure and the spherical-integral asymptotics of [7] give an independent evaluation.

The mismatch remains visible at finite \(N\). It affects the rounding of the transitions, and it appears in the selection estimate of Step 5 as the term \(-\operatorname{Re}(h_ih_j)\) in (8.3). That term is controlled by the vanishing overlap with the negative outliers.

## 6. Step 3: equilibria and the upper bound

Decompose \(M=R\,\nu+M_\perp\) into parts absolutely continuous and singular with respect to \(\nu\). At an equilibrium of (5.5):

- *Bulk.* \(\{s-H,R(s)\}+DI_k=0\) for \(\nu\)-a.e. \(s\). This Lyapunov equation has the unique positive solution
\[
R(s)=\frac D2\,(H-sI_k)^{-1},
\tag{6.1}
\]
which requires \(H> s\) on \(\operatorname{supp}\nu\). Hence \(H\geq b\).
- *Condensate.* \(\{s-H,M_\perp(ds)\}=0\), so \(M_\perp\) is carried by the spectrum of \(H\), and \(M_\perp(\{h\})\) lies in the \(h\)-eigenspace.
- *Normalization.* \(\int M=I_k\) becomes \(\frac D2G_\nu(H)+M_\perp(\mathbb R)=I_k\). For each eigenvalue \(h\) of \(H\),
\[
1=\frac D2\,G_\nu(h)+w_h,\qquad w_h\geq0 ,
\tag{6.2}
\]
with the right limit at \(h=b\).

Since \(G_\nu\) decreases above \(b\), (6.2) gives \(h\geq a_*\). If \(h>a_*\), then \(w_h>0\), and a condensate can sit at \(h\notin\operatorname{supp}\nu\) only if \(h\) is the limit of eigenvalues of \(S_N\) outside the bulk, that is a positive outlier \(\xi_i>a_*\). The multiplicity of \(h=\xi_i\) in \(H\) is at most that of the outlier: the mass of \(M_N\) on an interval isolating the outlier has rank at most the number of outlier eigenvectors, and the rank bound survives the limit. Therefore
\[
\lambda_j(H)\in\{a_*\}\cup\{\xi_i:\xi_i>a_*\},\qquad
\lambda_j(H)\leq\max(a_*,\xi_j)\quad(j=1,\dots,k).
\tag{6.3}
\]
Equilibria also carry no mass at the negative outliers \(-\xi_i<b\).

## 7. Step 4: invariant laws are supported on equilibria

Write \(\Delta(s)=sI_k-H\) and \(U(s)=\Delta(s)+\frac D2R(s)^{-1}\), and define the free fitness
\[
\mathcal F(M)=\operatorname{Tr}\int s\,M(ds)+\frac D2\int\log\det R(s)\,\nu(ds).
\tag{7.1}
\]
Using \(\int\dot M=0\) to replace \(s\) by \(\Delta(s)\) in the first term, one finds along (5.5)
\[
\dot{\mathcal F}=2\int\operatorname{Tr}\bigl(U R U\bigr)\,d\nu+2\int\operatorname{Tr}\bigl(\Delta\,M_\perp(ds)\,\Delta\bigr)\ \geq0,
\tag{7.2}
\]
with equality exactly when \(U=0\) \(\nu\)-a.e. and \(\Delta M_\perp=0\). These are the equilibrium conditions of Step 3. For \(k=1\), \(\mathcal F\) is the free fitness of the selection–mutation model: mean fitness plus \(D/2\) times the relative entropy term.

After any fixed positive length, the source in (5.5) gives \(R\geq aI_k\) for a uniform \(a>0\). So \(\mathcal F\) is bounded below; it is bounded above by the fixed mass. Under an invariant law, \(\mathcal F(M_L)\) has the same distribution at every \(L\) and is nondecreasing, hence constant almost surely. By (7.2) the law is supported on equilibria. Differentiation under the integral is justified by the lower bound on \(R\), bounded \(\Delta\), and the integrability of \(\operatorname{Tr}R\).

**Consequence.** Every subsequential limit of the stationary law of \(H_N\) is supported on matrices satisfying (6.3). In particular, the stationary overlap with the negative outlier eigenspaces tends to zero:
\[
\delta_N:=\mathbb E_{\pi_{N,k}}\operatorname{Tr}(E^\dagger\Sigma P\Sigma E)\to0
\tag{7.3}
\]
for any fixed set \(E\) of positive outlier eigenvectors. Here \(\Sigma E\) are the corresponding negative-outlier eigenvectors.

## 8. Step 5: selection of the outliers (lower bound)

Step 4 does not decide which equilibrium is selected: (5.5) also has equilibria in which an available outlier is empty. The finite-\(N\) injection decides. We first give the argument for \(k=1\), then for general \(k\).

### 8.1 The case \(k=1\)

Suppose \(\xi_1>a_*\). Let \(e=u_{N,1}\), with \(S_Ne=\xi_{N,1}e\). Let \(q=e^\dagger Pe=|e^\dagger w|^2\), \(h=e^\dagger\Sigma w\), and \(H_N=D/2+w^\dagger S_Nw\). From (5.2), and from (4.2) for the quadratic variation,
\[
dq=\Bigl[2q\,(\xi_{N,1}-H_N)+\frac{D}{2N}\Bigr]dL+d\mathcal M,\qquad
\frac{d[q]}{dL}=\frac DN\bigl[q(1-q)-q\operatorname{Re}(h^2)\bigr].
\tag{8.1}
\]
The first term in the drift is selection: the outlier grows relative to the plane when it is fitter than the current level \(H_N\). The second term is the finite-\(N\) mutation input into the outlier. For \(\eta>0\), Itô's rule and \(q/(q+\eta)^2\leq1/(4\eta)\) give
\[
\operatorname{drift}\log(q+\eta)\ \geq\ 2(\xi_{N,1}-H_N)\frac{q}{q+\eta}+\frac{D}{2N}\frac{\eta}{(q+\eta)^2}-\frac{D}{8N\eta}|h|^2 .
\]
In the stationary state the drift of the bounded function \(\log(q+\eta)\) has mean zero, and \(\mathbb E|h|^2\leq\delta_N\) by (7.3). Choose \(\eta=D\epsilon_N/N\) with \(\epsilon_N\to0\) and \(\delta_N/\epsilon_N\to0\), for example \(\epsilon_N=\sqrt{\delta_N}+N^{-1/2}\). Then
\[
2\,\mathbb E\Bigl[(H_N-\xi_{N,1})\frac{q}{q+\eta}\Bigr]\ \geq\ \frac1{2\epsilon_N}\mathbb E\Bigl[\Bigl(\frac{\eta}{q+\eta}\Bigr)^2\Bigr]-\frac{\delta_N}{8\epsilon_N}.
\tag{8.2}
\]
The left side is bounded, so \(\mathbb E[(\eta/(q+\eta))^2]=O(\epsilon_N)+O(\delta_N)\to0\): the outlier is never starved. The right side is then at least \(-o(1)\). Since \(H_N\) is bounded, \(\liminf\mathbb E H_N\geq\xi_1\). The upper bound (6.3) gives \(H\leq\xi_1\) in the limit, so \(H_N\to\xi_1\) in probability. Hence \(\gamma_{N,1}\to\sigma_H^2-D/2+\xi_1\).

### 8.2 General \(k\)

Let \(m=\min(k,\#\{i:\xi_i>a_*\})\). If \(m=0\), (6.3) already fixes every eigenvalue of \(H\) to \(a_*\). Otherwise let the columns of \(E\) be the \(m\) leading positive outlier eigenvectors, \(S_NE=E\Lambda_N\). Define the overlap matrix and its regularized inverse,
\[
Q_E=E^\dagger PE,\qquad A_\eta=(Q_E+\eta I_m)^{-1},\qquad T_\eta=\operatorname{Tr}A_\eta,\qquad V_\eta=W^\dagger E\,A_\eta\,E^\dagger W .
\]
\(V_\eta\) is a \(k\times k\) matrix with \(0\leq V_\eta\leq I_k\), rank at most \(m\), and \(\operatorname{Tr}V_\eta=m-\eta T_\eta\). The matrix version of the barrier \(\log(q+\eta)\) is \(\log\det(Q_E+\eta I_m)\). Its stationary drift has mean zero and splits into three parts:

- *Selection.* The deterministic part of (5.2), including the damping \(-DQ_E\), contributes \(2\operatorname{Tr}[\Lambda_N(I_m-\eta A_\eta)]-2\operatorname{Tr}(V_\eta H_N)\). This uses \(E^\dagger(S_NP+PS_N-2PS_NP)E=\{\Lambda_N,Q_E\}-2E^\dagger WCW^\dagger E\) with \(C=W^\dagger S_NW\).
- *Injection and noise.* Diagonalize \(Q_E\) by rotating \(E\) within its span, with eigenvalues \(q_i\), and choose the frame so that \(e_i^\dagger w_j=\sqrt{q_i}\delta_{ij}\). Put \(h_i=e_i^\dagger\Sigma w_i\). Both noises give the same quadratic variation, by (4.2):
\[
\frac{d[(Q_E)_{ij},\overline{(Q_E)_{ij}}]}{dL}=\frac{D}{2N}(q_i+q_j-2q_iq_j)-\frac DN\sqrt{q_iq_j}\operatorname{Re}(h_ih_j).
\tag{8.3}
\]
Together with the injection \((D/N)(k/2)T_\eta\) and \(k\geq m\), the Itô correction of the log-determinant gives at least
\[
\frac{D}{2N}\eta T_\eta^2-\frac{D}{2N}T_\eta\sum_i|h_i|^2 .
\tag{8.4}
\]
This uses \(\sum_iq_i/(q_i+\eta)=m-\eta T_\eta\) and, for the last term, Cauchy–Schwarz.
- *Leakage.* The last term of (8.4) is the leakage into the flux partners. With \(\eta=D\epsilon_N/N\) and \(T_\eta\leq m/\eta\), its mean is at most \(m\delta_N/(2\epsilon_N)\to0\).

As for \(k=1\), the bounded selection term forces \(\mathbb E(\eta T_\eta)^2=O(\epsilon_N)+O(\delta_N)\to0\), so \(\operatorname{Tr}V_\eta\to m\) in mean. By Ky Fan's principle, \(\operatorname{Tr}(V_\eta H_N)\leq\sum_{i\leq m}\lambda_i(H_N)+\|H_N\|_{\rm op}\,\eta T_\eta\). Substituting into the stationarity condition gives
\[
\liminf_{N\to\infty}\mathbb E_{\pi_{N,k}}\sum_{i=1}^m\lambda_i(H_N)\ \geq\ \sum_{i=1}^m\xi_i .
\tag{8.5}
\]

## 9. Step 6: conclusion

By (6.3) each \(\lambda_i(H)\leq\xi_i\) for \(i\leq m\) in the limit, so (8.5) forces \(\lambda_i(H_N)\to\xi_i\) for \(i\leq m\). The other \(k-m\) eigenvalues are at most \(a_*\) by (6.3) and at least \(a_*\) because every \(h\geq a_*\), so they converge to \(a_*\). Since \(\operatorname{Tr}F_N(s)=\operatorname{Tr}H_N-Dk/2\), (4.3) reads
\[
\Gamma_{N,k}=\sigma_H^2k-\frac{Dk}2+\mathbb E\operatorname{Tr}H_N+O(N^{-1})
\ \longrightarrow\ \sum_{j=1}^k\Bigl[\sigma_H^2-\frac D2+\max(a_*,\xi_j)\Bigr],
\]
and successive differences give (2.5). For a simple outlier \(\xi_i\), the mass of \(M_N\) on an interval isolating it has trace \(u_{N,i}^\dagger P_ku_{N,i}\). By (6.2) the limit is \(w_{\xi_i}=1-\frac D2G_\nu(\xi_i)=1-D/D_{c,i}\) if the outlier is occupied, and zero otherwise. This proves (2.6) and its multiplicity extension.

## 10. Discussion

**Zero bulk and finite-rank coupling.** For \(\nu=\delta_0\), \(a_*=D/2\) and \(D_{c,i}=2\xi_i\). Equations (2.5) and (2.6) reduce to \(\sigma_H^2-D/2+\max(D/2,\xi_i)\) and \(1-D/(2\xi_i)\) for a selected spike. With a nonzero bulk, the resolvent \(G_\nu\) replaces the inverse spike strength. As \(D\) decreases, the strongest spikes separate first. For an isolated spike above \(b\), the overlap vanishes continuously as \(D\uparrow D_{c,i}\), and the limiting exponent has a kink there. If \(G_\nu(b^+)<2/D\), the edge is pinned at \(b\), and a frame direction at the edge has condensate \(1-\frac D2G_\nu(b^+)\) at the endpoint. This is Kingman's condensation at the fittest type.

**Numerical check (\(k=1\)).** We simulated the projective dynamics (5.1) for \(k=1\), sampling \(dX\,w\) exactly, with \(\sigma_H^2=1\) and \(\sigma_A^2\in\{0,1\}\). The cases were a rank-one \(\Xi_N\) and a uniform bulk on \([0,1]\) plus an outlier, for \(N=300\)–\(400\). The stationary values of \(w^\dagger S_Nw\) and \(|u_{N,1}^\dagger w|^2\) agree with \(\max(a_*,\xi_1)-D/2\) and (2.6). This includes a case where forward scattering moves the system across the transition (rank one, \(\xi_1=0.8\): separated for \(\sigma_A=0\), not separated for \(\sigma_A^2=1\)). Script: `simulations/check_sigmaA.py`; raw output in `simulations/results_k1.txt`.

| \(\Xi_N\) | \(\xi_1\) | \(\sigma_A^2\) | \(\langle w^\dagger S_Nw\rangle\) sim / pred | overlap sim / pred |
|---|---|---|---|---|
| rank one | 2.0 | 0 | 1.500 / 1.500 | 0.750 / 0.750 |
| rank one | 2.0 | 1 | 1.003 / 1.000 | 0.502 / 0.500 |
| rank one | 0.8 | 0 | 0.302 / 0.300 | 0.378 / 0.375 |
| rank one | 0.8 | 1 | 0.006 / 0 | 0.008 / 0 |
| bulk \(U[0,1]\) + outlier | 2.0 | 0 | 1.500 / 1.500 | 0.726 / 0.725 |
| bulk \(U[0,1]\) + outlier | 2.0 | 1 | 1.003 / 1.000 | 0.453 / 0.451 |

The first row used \(N=400\) and the others \(N=300\).

**Transport interpretation.** A supercritical spike creates an eigenchannel whose transmission decays faster than those at the upper edge of the remaining Lyapunov exponents. The transition is at the largest positive exponents, the most strongly reflected eigenchannels. The conductance of a long localized wire is governed instead by the smallest positive exponent. Equation (5.5) relaxes on lengths of order \(\ell\) and \(1/\xi_i\), not \(N\ell\). This suggests that the separated channel is visible already in the diffusive regime \(\ell\ll L\ll N\ell\), but our order of limits does not show this.

**Open directions.**

- Finite-\(N\) rounding and critical fluctuations, which require a different scaling.
- The smallest exponents, with \(k\) comparable to \(N\).
- Time-reversal-symmetric classes \(\beta=1,4\), where \(\Xi_N\) must respect the symmetry. One expects the same \(\beta\)-independent thresholds.
- Detuned gratings, where the drift has a part that does not commute with \(S_N\).
- Couplings \(\Xi_N(z)\) that vary along the wire.
- Other noncompact symmetric spaces, such as the chiral and Bogoliubov–de Gennes classes. Equation (2.1) and the MBM model of [4] are both isotropic Brownian motions on a noncompact symmetric space \(G/K\) with a constant drift in \(\mathfrak p\). `closure_lemma.md` proves Steps 1–4 for this general setting under three explicit conditions: trace-type noise contractions, a balanced orbit, and a scalar Itô correction. It also shows that the selection step depends on the class only through the noise's partner directions.

## References

1. O. N. Dorokhov, *Transmission coefficient and the localization length of an electron in N bound disordered chains*, JETP Lett. **36**, 318 (1982).
2. P. A. Mello, P. Pereyra, and N. Kumar, *Macroscopic approach to multichannel disordered conductors*, Ann. Phys. **181**, 290–317 (1988). [DOI](https://doi.org/10.1016/0003-4916%2888%2990169-8)
3. C. W. J. Beenakker, *Random-matrix theory of quantum transport*, Rev. Mod. Phys. **69**, 731 (1997).
4. W. Feng and J. T. Chalker, *Random matrix products with phase transitions in the Lyapunov exponent spectrum*, manuscript (2026).
5. A. Yariv, *Coupled-mode theory for guided-wave optics*, IEEE J. Quantum Electron. **9**, 919 (1973).
6. J. F. C. Kingman, *A simple model for the balance between selection and mutation*, J. Appl. Probab. **15**, 1 (1978).
7. A. Guionnet and J. Husson, *Asymptotics of \(k\) dimensional spherical integrals and applications*, ALEA **19**, 769–797 (2022). [arXiv:2101.01983](https://arxiv.org/abs/2101.01983)
8. R. A. Römer and H. Schulz-Baldes, *The random phase property and the Lyapunov spectrum for disordered multi-channel systems*, J. Stat. Phys. **140**, 122–153 (2010). [arXiv:0910.5808](https://arxiv.org/abs/0910.5808)
