# Why the flow-plus-functional proof works: an abstract closure lemma

Companion to `dmpk_lyapunov_phase_transition.md` (the "main note"). Equation numbers like (5.5) refer to it.

## 0. The short answer

The large-\(N\) proof in the main note has four layers. Each is an instance of a standard structure.

| Layer in the main note | What it uses | Underlying principle |
|---|---|---|
| Closure, eq. (5.5) | isotropic noise; the plane's block weights are fixed | **Mean field.** A fixed-rank plane in an \(N\)-dimensional isotropic diffusion sees the rest of the space only through traces (§§1–4). |
| Equilibria, §6 | explicit solution of a Lyapunov equation | **KKT conditions** of a concave maximization (§6.3). |
| Monotone functional, (7.2) | a computation | **Gradient flow.** (5.5) is the Fisher–Rao/Bures gradient ascent of the free fitness \(\mathcal F\), and (7.2) is Fisher's fundamental theorem (§6.2). |
| Selection, §8 | finite-\(N\) injection plus a log barrier | **Boundary degeneracy.** The gradient metric vanishes on extinct types, which creates spurious boundary equilibria. Finite-\(N\) mutation removes them (§§6.3, 7). |

The functional \(\mathcal F\) also has a static meaning. It is the large-\(N\) free energy of the Gibbs measure in the MBM model: energy \(\operatorname{Tr}\int s\,M\), minus the temperature \(D/\beta\) times the large-deviation rate of the spectral measure of a Haar-random plane (§6.4). Hence:

- **MBM (static route).** The stationary law of \(M\) is \(\approx e^{(\beta N/D)\mathcal F(M)}\). By Varadhan's lemma it concentrates on \(\operatorname{argmax}\mathcal F\), and \(\sup\mathcal F\) is the Guionnet–Husson spherical-integral limit.
- **DMPK (dynamic route).** There is no Gibbs law, but the large-\(N\) dynamics of \(M\) is gradient ascent of the same \(\mathcal F\). With saddle escape at finite \(N\), it also ends at \(\operatorname{argmax}\mathcal F\).
- **Exponents.** In both cases \(\gamma_j=\lambda_p-D/2+h_j\), where the \(h_j\) are the eigenvalues of \(H\), **the Lagrange multiplier of the constraint \(\int M=I_k\)**. The transition is condensation: once the bulk can no longer absorb the mass, the multiplier is pinned at an outlier. This is the same mechanism as Bose–Einstein condensation, with \(H\) as chemical potential, \(D/2\) as temperature and \(G_\nu\) as the density of excited states.

The finite-\(N\) DMPK diffusion differs from a reversible (Gibbs) diffusion only in \(O(k^2)\) of its \(O(Nk)\) tangent directions (main note §5.3). These do not appear in the large-\(N\) flow, so both routes reach the same maximizer.

What is proved here, under explicit hypotheses:

- the closure lemma (Theorem 1);
- the upper bound;
- the variational and gradient structure.

The selection step depends on the symmetry class through one condition, stated in §7. §8 lists what is proved and what is open.

## 1. Setting and hypotheses

Let \(V=\mathbb C^n\) with \(n\propto N\). Real and quaternionic classes are complexified.

**(S) Group and dynamics.**

- \(G\subset GL(V)\) is a closed subgroup, closed under \(\dagger\), with Lie algebra \(\mathfrak g=\mathfrak k\oplus\mathfrak p\): anti-Hermitian elements \(\mathfrak k\) and Hermitian elements \(\mathfrak p\). \(K=G\cap U(V)\).
- The drift is \(S_N\in\mathfrak p\), with \(\sup_N\|S_N\|<\infty\).
- The dynamics is
\[
dT=(S_N\,dt+\circ dX)T,\qquad dX=dX_{\mathfrak p}+dX_{\mathfrak k},
\]
with independent centred Gaussian increments in \(\mathfrak p\) and \(\mathfrak k\), whose laws are \(\operatorname{Ad}(K)\)-invariant.
- Let \(\mathfrak a\subset\mathfrak p\) be maximal abelian. For fixed \(k\), assume that the \(k\) largest weights of \(V\) are the same for every element of the open positive Weyl chamber. Let \(V_0\) be the sum of the corresponding weight spaces. This holds for \(GL(N)\), whose weights are \(e_i\), and for the transfer-matrix groups \(U(N,N)\), \(Sp(2N,\mathbb R)\) and \(SO^*(4N)\) in their defining representations, whose weights are \(\pm e_i\), when \(k\leq N\).
- Write \(\mathcal O_k=K\cdot V_0\subset\operatorname{Gr}_k(V)\). Its points are represented by projectors \(P\) and orthonormal frames \(W\).

**Blocks.** Let \(V=\bigoplus_\alpha V_\alpha\) be the decomposition into \(K\)-isotypic components. Their number is bounded independently of \(N\). Write \(\Pi_\alpha\) for the orthogonal projections and \(n_\alpha=\dim V_\alpha/N\).

**(N) Trace-type contractions.** There are entrywise nonnegative, \(N\)-independent matrices \(c^{\mathfrak p},c^{\mathfrak k}\) indexed by blocks, and a constant \(C\), such that for every \(Y\in\operatorname{End}(V)\)
\[
\begin{aligned}
\mathbb E[dX_{\mathfrak p}\,Y\,dX_{\mathfrak p}]&=\sum_{\alpha\beta}c^{\mathfrak p}_{\alpha\beta}\,\frac{\operatorname{Tr}(\Pi_\alpha Y)}{N}\,\Pi_\beta\,dt+\mathcal R_{\mathfrak p}(Y)\,dt,\\
\mathbb E[dX_{\mathfrak k}\,Y\,dX_{\mathfrak k}]&=-\sum_{\alpha\beta}c^{\mathfrak k}_{\alpha\beta}\,\frac{\operatorname{Tr}(\Pi_\alpha Y)}{N}\,\Pi_\beta\,dt+\mathcal R_{\mathfrak k}(Y)\,dt,
\end{aligned}
\qquad \|\mathcal R(Y)\|_{\rm op}\leq\frac CN\|Y\|_{\rm op},
\]
and \(\mathbb E|a^\dagger dX\,b|^2\leq C|a|^2|b|^2\,dt/N\).

**(B1) Balanced orbit.** For every \(P\in\mathcal O_k\) and frame \(W\) of \(P\), \(W^\dagger\Pi_\alpha W=\kappa_\alpha I_k\), with constants \(\kappa_\alpha\geq0\) and \(\sum_\alpha\kappa_\alpha=1\).

**(B2) Scalar Itô correction.** \(\sum_\alpha n_\alpha(c^{\mathfrak p}-c^{\mathfrak k})_{\alpha\beta}\) does not depend on \(\beta\). Equivalently, \(\frac12\mathbb E[dX\,dX]/dt\) is a multiple of the identity up to \(O(1/N)\).

**(E) Ellipticity.** The noise vector fields span the tangent space of \(\mathcal O_k\). Then the stationary law \(\pi_{N,k}\) of \(P\) is unique.

**Spectral data.** Let \(\nu_{\alpha,N}(f)=\operatorname{Tr}(\Pi_\alpha f(S_N))/(Nn_\alpha)\), the spectral law of \(S_N\) seen from block \(\alpha\), and assume \(\nu_{\alpha,N}\to\nu_\alpha\) weakly. Define
\[
\lambda_{\mathfrak p}=\sum_{\alpha\beta}n_\alpha c^{\mathfrak p}_{\alpha\beta}\kappa_\beta,\qquad
D=\sum_{\alpha\beta}n_\alpha (c^{\mathfrak p}+c^{\mathfrak k})_{\alpha\beta}\kappa_\beta,\qquad
\nu_{\rm eff}=\frac1D\sum_{\alpha\beta}n_\alpha (c^{\mathfrak p}+c^{\mathfrak k})_{\alpha\beta}\kappa_\beta\,\nu_\alpha .
\]
These have a direct meaning:

- \(\lambda_{\mathfrak p}\) is the rate at which strain noise stretches a plane.
- \(D\) is the total rate at which a plane is mixed into its complement, by strain and rotation together.
- \(\nu_{\rm eff}\) is the spectral law of \(S_N\) seen by the mass that the noise injects into the plane.

*Remarks on the hypotheses.*

- (N) is Wick's theorem plus invariant theory. In \(\mathbb E[dX\,Y\,dX]\), the pairing that contracts the two indices of \(Y\) with each other gives \(N\) terms of size \(1/N\), which is a trace and is \(O(1)\). The other pairings give \(Y\), \(Y^{\mathsf T}\) or their images under fixed matrices, at size \(O(1/N)\).
- (B1) concerns \(K\)-invariants of \(P\), namely the eigenvalues of \(W^\dagger\Pi_\alpha W\). These are constant on the \(K\)-orbit, so (B1) only needs checking at \(V_0\). In the transfer-matrix classes, \(V=V_+\oplus V_-\) and \(\mathfrak p\) anticommutes with \(\Sigma=\Pi_+-\Pi_-\). The positive weight vectors spanning \(V_0\) are mapped by \(\Sigma\) to negative ones, so \(V_0\perp\Sigma V_0\). Then \(W^\dagger\Sigma W=0\) and \(\kappa_\pm=\frac12\).

## 2. Lemma 1: the plane stays on a compact \(K\)-orbit

**Lemma 1.**
(a) \(G\cdot V_0=K\cdot V_0=\mathcal O_k\).
(b) Whenever the \(k\)-th and \((k+1)\)-st singular values of \(g\in G\) are separated, its top right singular \(k\)-plane lies in \(\mathcal O_k\).

*Proof.* (a) \(V_0\) is a sum of \(\mathfrak a\)-weight spaces with the largest values on the chamber. \(A\) preserves each weight space. The positive root spaces \(\mathfrak n\) raise weights, so \(N_+=\exp\mathfrak n\) preserves \(V_0\). By the Iwasawa decomposition \(G=KAN_+\), \(G\cdot V_0=K\cdot V_0\).

(b) Write \(g=k_1ak_2\) (Cartan decomposition), with \(\log a\) in the closed positive chamber after a Weyl-group reflection. Then \(g^\dagger g=k_2^\dagger a^2k_2\). The top-\(k\) eigenspace of \(a^2\) is \(V_0\) by (S), so the top right singular plane is \(k_2^\dagger V_0\in\mathcal O_k\). \(\square\)

So the evolving plane lives on a compact homogeneous space for any drift and any noise in \(\mathfrak g\). The volume-to-exponent identification of main note §4 goes through, using Haar initialization on \(\mathcal O_k\) and (b).

## 3. Lemma 2: the horizontal frame lift

**Lemma 2.** Let \(W\) be an orthonormal frame of \(P_t\in\mathcal O_k\). A horizontal lift satisfies
\[
dW=Q(S_N+Z_0)W\,dt+Q\,dX\,W-\tfrac12\,W\,\Lambda\,dt,\qquad
Z_0=\tfrac12\,\mathbb E[dX\,(Q-P)\,dX]/dt,\quad \Lambda=W^\dagger\mathbb E[dX^\dagger Q\,dX]W/dt .
\]

*Proof.* The Itô form of the SDE is \(dT=(S_N+\Gamma_0)T\,dt+dX\,T\), with \(\Gamma_0=\frac12\mathbb E[dX\,dX]/dt\). The new frame spans \(W+Z\), where \(Z=(S_N\,dt+\Gamma_0\,dt+dX)W\). Write \(Z=Wa+b\), with \(a=W^\dagger Z\) and \(b=QZ\). Then \(\operatorname{span}(W+Z)=\operatorname{span}(W+b(I+a)^{-1})\).

To Itô order, \(b(I+a)^{-1}=b-ba\), and \(ba\to Q\,\mathbb E[dX\,P\,dX]\,W\,dt\). The plane therefore moves by
\[
\beta=Q(S_N+\Gamma_0)W\,dt-Q\,\mathbb E[dX\,P\,dX]\,W\,dt+Q\,dX\,W .
\]
Orthonormalizing \(W+\beta\) with \(\beta\perp W\) gives \(W+\beta-\frac12W\beta^\dagger\beta\). Finally, \(\beta^\dagger\beta\to\Lambda\,dt\) and \(\Gamma_0-\mathbb E[dX\,P\,dX]/dt=Z_0\). \(\square\)

\(Z_0\) is the Stratonovich correction \(\frac12\mathbb E[dX^2]\) minus the curvature of the Grassmannian. If \(Z_0\) were not a scalar on the plane, it would act as an additional \(K\)-invariant drift. Hypothesis (B2) excludes this, and §5.4 shows that it is not automatic.

## 4. Theorem 1 (closure)

**Theorem 1.** Assume (S), (N), (B1), (B2) and (E). Fix \(k\), let \(P\sim\pi_{N,k}\), and let \(M_N(ds)=W^\dagger E_{S_N}(ds)W\), \(F_N(f)=\int f\,dM_N\) and \(H_N=\frac D2I_k+F_N(s)\). Then:

(i) \(\displaystyle\Gamma_{N,k}=\lambda_{\mathfrak p}\,k+\mathbb E\operatorname{Tr}(S_NP)+O\bigl((k^2+k)/N\bigr)\).

(ii) For bounded continuous \(f\),
\[
dF_N(f)=\Bigl[2F_N(sf)-\{H_N,F_N(f)\}+D\,\nu_{{\rm eff},N}(f)\,I_k+O\bigl((k+1)\|f\|_\infty/N\bigr)\Bigr]dt+d\mathcal M_{N,f},
\qquad d[\mathcal M_{N,f}]\leq C\|f\|_\infty^2\,dt/N .
\]

(iii) Every subsequential limit of the stationary laws of \(M_N\) is an invariant law of
\[
\dot M=\{sI_k-H,M\}+D\,\nu_{\rm eff}\,I_k,\qquad H=\tfrac D2I_k+\textstyle\int s\,M ,
\]
which is (5.5) with \((D,\nu_{\rm eff})\).

Consequently §§6–7 of the main note apply word for word. Every limit law is supported on equilibria, and with \(a_*\) and the outliers \(\xi_j\) defined relative to \(\nu_{\rm eff}\),
\[
\lambda_j(H)\leq\max(a_*,\xi_j),\qquad
\limsup_{N\to\infty}\Gamma_{N,k}\leq\sum_{j\leq k}\Bigl[\lambda_{\mathfrak p}-\frac D2+\max(a_*,\xi_j)\Bigr].
\]

*Proof.* Three facts are used repeatedly. By (B1), \(\operatorname{Tr}(\Pi_\alpha P)=k\kappa_\alpha\) and \(\operatorname{Tr}(\Pi_\alpha Q)=Nn_\alpha-k\kappa_\alpha\). By (N) and (B1), \(W^\dagger(\sum_\beta x_\beta\Pi_\beta)W=(\sum_\beta x_\beta\kappa_\beta)I_k\).

(i) Since \(\log\mathcal V_k=\frac12\log\det(Y^\dagger Y)\), \(d\log\mathcal V_k=\operatorname{Tr}(S_NP)\,dt+\frac12\operatorname{Tr}(P\circ(dX+dX^\dagger))\). The rotation part cancels, because \(dX_{\mathfrak k}+dX_{\mathfrak k}^\dagger=0\). The Itô correction of \(\operatorname{Tr}(P\circ dX_{\mathfrak p})\) is \(\operatorname{Tr}(P\,\mathbb E[dX_{\mathfrak p}QdX_{\mathfrak p}])\). By (N) and (B1) this is
\[
\sum_{\alpha\beta}c^{\mathfrak p}_{\alpha\beta}\Bigl(n_\alpha-\frac{k\kappa_\alpha}N\Bigr)k\kappa_\beta+O(k/N)=\lambda_{\mathfrak p}k+O\bigl((k^2+k)/N\bigr).
\]
The martingale has bounded quadratic variation per unit time. Ergodicity and Lemma 1 then give (i).

(ii) Apply Itô's rule to \(W^\dagger f(S_N)W\) using Lemma 2.

- *Stretching.* \(W^\dagger fQS_NW+W^\dagger S_NQfW=2F(sf)-\{F(s),F(f)\}\).
- *\(Z_0\) term.* \(\Gamma_0\) is a scalar up to \(O(1/N)\) by (B2). The norm of \(\mathbb E[dX\,P\,dX]/dt\) is \(O((k+1)/N)\), because its trace coefficients are \(\operatorname{Tr}(\Pi_\alpha P)/N\leq k/N\). Hence \(QZ_0W=O((k+1)/N)\).
- *Renormalization.* \(\Lambda=\sum c_{\alpha\beta}(\operatorname{Tr}\Pi_\alpha Q/N)\kappa_\beta\,I_k+O(1/N)=(D+O(k/N))I_k\), with \(c=c^{\mathfrak p}+c^{\mathfrak k}\). This gives \(-DF(f)\).
- *Injection.* \(W^\dagger\mathbb E[dX^\dagger QfQ\,dX]W\). The \(\mathfrak k\)-part has a minus sign from \(dX_{\mathfrak k}^\dagger=-dX_{\mathfrak k}\), which cancels the minus sign in (N). The result is \(\sum c_{\alpha\beta}\kappa_\beta\operatorname{Tr}(\Pi_\alpha QfQ)/N\cdot I_k+O(\|f\|/N)\). Since \(\operatorname{Tr}(\Pi_\alpha QfQ)=\operatorname{Tr}(\Pi_\alpha f)+O(k\|f\|)\), this equals \(D\nu_{{\rm eff},N}(f)I_k+O((k+1)\|f\|/N)\).

The martingale entries are \(a^\dagger dX\,b\) with \(|a|,|b|\leq\|f\|\), so their quadratic variation is \(O(\|f\|^2/N)\) by (N).

(iii) is identical to main note §5.2, using Lemma 1 for compactness and the stationary frame law. \(\square\)

**What each hypothesis does.**

- (N) makes the injection and renormalization terms deterministic and proportional to a spectral measure. Without (N), the plane's environment would not self-average.
- (B1) makes them proportional to \(I_k\). Without (B1), the plane would see the spectrum with direction-dependent weights, and the equation would involve the matrices \(W^\dagger\Pi_\alpha W\) as extra unknowns.
- (B2) removes an extra \(K\)-invariant drift.

## 5. Examples and a non-example

### 5.1 MBM [paper]

There is one block, with \(n=1\) and \(\kappa=1\), and \(\mathcal O_k\) is the full Grassmannian. From \(\mathbb E[dH\,Y\,dH]=(\operatorname{Tr}Y\,I+\eta_\beta Y^{\mathsf T})/N\), one has \(c^{\mathfrak p}=\sigma_H^2\) and \(c^{\mathfrak k}=\sigma_A^2\), with the \(Y^{\mathsf T}\) term in \(\mathcal R\). So \(\lambda_{\mathfrak p}=\sigma_H^2\), \(D=\sigma_H^2+\sigma_A^2\) and \(\nu_{\rm eff}=\mu\). (B2) holds trivially, for \(\beta=1,2\).

### 5.2 DMPK, unitary class, with forward scattering (main note)

There are two blocks \(V_\pm\), with \(n_\pm=1\) and \(\kappa_\pm=\frac12\). By (4.1) of the main note,
\[
c^{\mathfrak p}_{+-}=c^{\mathfrak p}_{-+}=\sigma_H^2,\qquad c^{\mathfrak k}_{++}=c^{\mathfrak k}_{--}=\sigma_A^2 .
\]
So \(\lambda_{\mathfrak p}=\sigma_H^2\) and \(D=\sigma_H^2+\sigma_A^2\). (B2) holds because both column sums are \(\sigma_H^2-\sigma_A^2\). Finally \(\nu_+=\nu_-=\nu\): since \(\Sigma S\Sigma=-S\) and the sectors have equal size, \(\operatorname{Tr}(\Sigma f(S))=0\). Theorem 1 recovers (5.5).

### 5.3 DMPK, orthogonal class \(\beta=1\) (closure only)

Here \(K=\{\operatorname{diag}(u,\bar u)\}\cong U(N)\), the backscattering \(dB\) is complex symmetric, and \(d\beta=\overline{d\alpha}\).

- **(N).** Wick's theorem gives the same trace terms as in 5.2. The additional pairings from \(dB=dB^{\mathsf T}\) and from \(d\beta=\overline{d\alpha}\) give \(Y^{\mathsf T}\)-type terms, which are \(O(1/N)\).
- **(B1).** It follows from \(W^\dagger\Sigma W=0\).
- **(B2).** \(\mathbb E[dB\,dB^\dagger]=\mathbb E[dB^\dagger dB]=\sigma_H^2(1+1/N)I\), and \(\mathbb E[d\alpha^2]=\mathbb E[\overline{d\alpha}^2]=-\sigma_A^2I\).

So **closure and the upper bound hold for \(\beta=1\) with the same \(D\), \(\lambda_{\mathfrak p}\) and \(\nu\)**. The selection step is open (§7).

### 5.4 Non-example: unequal forward scattering in the two sectors

Let \(d\alpha\) and \(d\beta\) have strengths \(\sigma_{A+}^2\neq\sigma_{A-}^2\). The noise is still \(K\)-invariant and flux preserving, and (N) and (B1) hold, but (B2) fails. Then
\[
QZ_0W=-\tfrac14\bigl(\sigma_{A+}^2-\sigma_{A-}^2\bigr)(1-k/N)\,\Sigma W .
\]
Since \(f(S)\Sigma+\Sigma f(S)=2f_{\rm even}(S)\Sigma\), equation (ii) acquires the term
\[
-\tfrac12\bigl(\sigma_{A+}^2-\sigma_{A-}^2\bigr)\,W^\dagger\Sigma f_{\rm even}(S_N)W .
\]
This involves a new matrix measure, \(W^\dagger\Sigma E_{S_N}(ds)W\): the plane's imbalance between the two sectors, resolved by \(|s|\). So the equation does not close in \(M\) alone, and (B2) is a genuine condition.

The plane still stays isotropic, as it must. The \(\Sigma W\) drift is exactly cancelled by the noise's second-order term in \(d(W^\dagger\Sigma W)\).

In a real wire, both forward-scattering blocks come from the same potential and have equal strength, so (B2) is the physical case. What the large-\(N\) exponents are when (B2) fails is open.

## 6. Why the limiting equation selects the answer: the variational structure

Write \(\nu=\nu_{\rm eff}\). Decompose \(M=R\,\nu+M_\perp\), where the singular part \(M_\perp\) consists of atoms at outliers.

### 6.1 Free fitness

\[
\mathcal F(M)=\operatorname{Tr}\!\int s\,M(ds)+\frac D2\int\log\det R(s)\,\nu(ds)
\]
is defined on \(\mathcal M_k\): positive matrix measures with \(\int M=I_k\), whose atoms sit at outliers, with rank bounded by the outlier multiplicity. \(\mathcal F\) is concave, because \(M\mapsto R\) is linear and \(\log\det\) is concave. The rank bound is not convex, but this does no harm, since \(\mathcal F\) is linear in the atoms.

### 6.2 (5.5) is a gradient ascent, and (7.2) is Fisher's theorem

Define the *free fitness density*, i.e. the variational derivative,
\[
\mathcal G(s)=\frac{\delta\mathcal F}{\delta M}=sI_k+\frac D2R(s)^{-1}\quad(\nu\text{-a.e.}),\qquad \mathcal G(s)=sI_k\quad\text{at atoms}.
\]
Then
\[
\boxed{\ \dot M=\{\mathcal G-H,\,M\},\qquad H=\tfrac12\int\{\mathcal G,dM\}=\tfrac D2I_k+\int s\,M\ }
\]
is exactly (5.5). On the absolutely continuous part, \(\{\mathcal G-H,R\}=\{s-H,R\}+\frac D2\{R^{-1},R\}=\{s-H,R\}+DI_k\). On atoms, \(\{s-H,M_\perp\}\). And \(\frac12\int\{\frac D2R^{-1},R\}\,d\nu=\frac D2I_k\).

This is the gradient of \(\mathcal F\) for the metric
\[
\langle\!\langle\{\Phi,M\},\{\Psi,M\}\rangle\!\rangle=\int\operatorname{Tr}\bigl(\Phi\{\Psi,M\}\bigr),
\]
restricted to the constraint \(\int M=I_k\), with \(H\) as the Lagrange multiplier.

- For \(k=1\) this is the Shahshahani (Fisher–Rao) metric, \(\int\dot m^2/(2m)\), and the flow is the replicator–mutator equation (3.1) of the main note.
- For \(k>1\) it is the symmetric-logarithmic-derivative (Bures) metric of quantum information.

The rate of ascent is the squared gradient norm:
\[
\dot{\mathcal F}=2\int\operatorname{Tr}\bigl((\mathcal G-H)M(\mathcal G-H)\bigr)\geq0 .
\]
This is (7.2), and it is Fisher's fundamental theorem of natural selection: mean fitness increases at a rate equal to the variance in fitness.

### 6.3 Maximizers, Lagrange multipliers and spurious equilibria

The KKT conditions for \(\max_{\mathcal M_k}\mathcal F\) are:

- **Bulk.** \(\mathcal G=H\) on the bulk, i.e. \(R=\frac D2(H-s)^{-1}\). This is (6.1).
- **Atoms.** For an atom of weight \(A\) at an outlier \(\xi\), \(\operatorname{Tr}((\xi-H)\,\delta A)\leq0\) for every admissible variation. So an occupied direction has \(h=\xi\), and an unoccupied outlier needs \(\xi\leq h\).
- **Normalization.** This is (6.2).

For \(k=1\), with the bulk optimized and atom weight \(w\) at \(\xi_1\), \(\mathcal F(w)\) is concave with maximizer \(w=\max(0,1-\frac D2G_\nu(\xi_1))\) and multiplier \(h=\max(a_*,\xi_1)\). For general \(k\), the maximizer occupies \(\xi_1,\dots,\xi_m\).

The **selected equilibrium is the maximizer of \(\mathcal F\)**. The upper bound of the main note, \(\lambda_j(H)\leq\max(a_*,\xi_j)\), is the KKT inequality.

Every other equilibrium of (5.5) leaves empty an outlier \(\xi>h\), which violates the atom KKT condition. It is an equilibrium only because the metric degenerates there: a direction of zero mass has zero gradient, so replicator dynamics cannot recreate an extinct type. It is a saddle, since a small mass at \(\xi\) grows at rate \(2(\xi-h)\). At finite \(N\), the injection of order \(1/N\) into every outlier eigenvector removes the degeneracy. The log-barrier argument of main note §8 is a quantitative version of "the stationary law puts no mass near a saddle of a gradient ascent with nondegenerate noise".

**Numerical check of the variational principle** (`simulations/check_varprinciple.py`), for \(k=1\), maximizing \(\mathcal F\) directly over the atom weight and the bulk density:

| \(\nu\) | \(D\) | \(\xi\) | \(w_{\rm opt}\) / \(1-\frac D2G_\nu(\xi)\) | \(\sup\mathcal F\) / \(\frac D2J_{\rm GH}(\nu,2/D,\xi)\) |
|---|---|---|---|---|
| semicircle | 0.5 | 1.5 | 0.8090 / 0.8090 | 0.81787 / 0.81787 |
| semicircle | 1.0 | 1.5 | 0.6180 / 0.6180 | 0.48231 / 0.48231 |
| semicircle | 2.0 | 1.5 | 0.2361 / 0.2361 | 0.15777 / 0.15777 |
| uniform \([-1,1]\) | 1.0 | 2.0 | 0.7253 / 0.7253 | 0.82947 / 0.82947 |
| uniform \([-1,1]\) | 2.0 | 2.0 | 0.4507 / 0.4507 | 0.35208 / 0.35208 |
| uniform \([-1,1]\) | 4.0 | 2.0 | 0 / 0 (subcritical) | 0.08265 / 0.08265 |

Here \(J_{\rm GH}\) is the function \(J(\mu,\theta,\xi)\) of the paper's End Matter, eq. (J). For the semicircle, \(G_\nu(b^+)=2\) is finite. When \(D<1\) the bulk saturates, and the maximization then needs an edge condensate at \(b\), as §6 of the main note predicts.

### 6.4 \(\mathcal F\) is the large-\(N\) free energy of the MBM Gibbs measure

Let \(W\) be a Haar-random \(k\)-frame (Dyson index \(\beta\)). Then \(M_W(ds)=W^\dagger E_{S_N}(ds)W\) satisfies a large-deviation principle at speed \(N\) with rate
\[
I(M)=-\frac\beta2\int\log\det R\,d\nu ,
\]
where atoms at outliers are free.

For \(k=1\): the weights \(|\langle w,e_i\rangle|^2\) are normalized \(\mathrm{Gamma}(\beta/2)\) variables. Tilting each weight to mean \(r(s_i)\) costs \(\frac\beta2(r-1-\log r)\). Summing over \(i\), with \(\int r\,d\nu\) fixed, gives \(I\). An atom of fixed weight costs \(o(N)\) once the bulk is rescaled. These are the random-spectral-measure LDPs of Gamboa, Nagel and Rouault, including the matrix case. **The references should be checked.**

The Gibbs weight is \(e^{(\beta N/D)\operatorname{Tr}\int s\,M}\), so the stationary law of \(M\) in MBM is \(\approx e^{(\beta N/D)\mathcal F(M)}\). By Varadhan's lemma,
\[
\frac1N\log Z_{N,k}\to\frac\beta D\sup_{\mathcal M_k}\mathcal F ,
\]
and \(M\) concentrates on \(\operatorname{argmax}\mathcal F\). This is the content of the Guionnet–Husson asymptotics used in the paper, as the table above confirms.

**One-sentence version of both proofs.** For a fixed-rank subspace driven by isotropic noise and a drift, the stationary large-\(N\) state maximizes energy plus temperature times the entropy of the spectral measure the subspace sees. The Lyapunov exponents are \(\lambda_{\mathfrak p}-D/2\) plus the Lagrange multipliers of the normalization. A BBP-type transition occurs when the bulk can no longer absorb the normalization and the multiplier condenses onto an outlier.

## 7. Selection in general

The barrier argument of main note §8 needs three things.

1. **Injection into the outliers.** The drift of \(P\) contains \(Q\,\mathbb E[dX\,P\,dX^\dagger]\,Q\). On an outlier eigenvector \(e\) this equals \(\sum_{\alpha\beta}c_{\alpha\beta}(k\kappa_\alpha/N)\,e^\dagger\Pi_\beta e\). This is \(\gtrsim k/N\) as soon as the noise connects all blocks, which holds in every example above.
2. **The main quadratic-variation term.** The trace-type Wick pairing gives \(\frac D{2N}(q_i+q_j-2q_iq_j)\) in (8.3), with the same structure in every class. The positive barrier term (8.4) comes from it.
3. **Partner control.** The other Wick pairings give terms \(-\frac DN\sqrt{q_iq_j}\operatorname{Re}(h_ih_j)\), with \(h_i=e_i^\dagger\mathcal J w_i\). Here \(\mathcal J\) runs over a finite set of fixed operators built from the invariant forms: \(\Sigma\) in the unitary DMPK class, and in addition time reversal \(\mathcal T\) for \(\beta=1\), and Kramers pairing for \(\beta=4\). The barrier survives if, for each selected \(e_i\) and each \(\mathcal J\), one of the following holds:
   - \(\mathcal Je_i\) is an eigenvector for a spectral value with zero limiting stationary mass. Then the leakage is \(\leq\delta_N/\epsilon_N\to0\). This is the unitary DMPK case, where \(\Sigma e\) is a negative outlier.
   - \(\mathcal Je_i\propto e_i\). Then \(|h_i|^2\leq q_i\), and the term is \(O(1/N)\). This is expected for \(\beta=1\), where \(\Xi=\Xi^{\mathsf T}\) gives Takagi-paired outliers with \(\mathcal Te\propto e\).
   - \(\mathcal J\) pairs selected outliers with each other, and a symmetry forces equal overlaps \(q_i=q_{\pi(i)}\). This is expected for \(\beta=4\), with \(k\) counted in Kramers pairs.

   It fails if a selected outlier has a partner of order-one overlap with the plane that is neither itself nor symmetric to it. In that case the finite-\(N\) seeding could be cancelled by leakage.

For MBM the selection step is not needed, because the Gibbs measure gives it. Running the barrier argument there would still be a useful consistency check.

## 8. Status

| | Closure (Thm 1) | Upper bound | Variational structure | Selection | Full result |
|---|---|---|---|---|---|
| MBM, \(\beta=1,2\) | yes | yes | yes | from the Gibbs measure | yes (paper) |
| DMPK unitary, \(\sigma_H,\sigma_A\) | yes | yes | yes | yes (main note §8) | yes |
| DMPK orthogonal, \(\beta=1\) | yes (§5.3) | yes | yes | condition 3, expected | **numerics agree** (§9) |
| DMPK symplectic, \(\beta=4\) | (N), (B1), (B2) to check | | | Kramers counting | **numerics agree** (§9) |
| Chiral, BdG and complexified classes | (S), (N), (B1), (B2) to check | | | partner structure to check | **numerics agree** for all seven tested (§9) |
| Unequal forward scattering | **fails** (B2), no closure | | | | open |

The numerics of §9 support the full result in every class tested. What remains is analytic: verifying (N), (B1), (B2) and the partner condition class by class, starting with \(\beta=1\) DMPK.

## 9. Numerical check across symmetry classes

`simulations/cartan_classes.py` simulates \(dT=(S\,dt+\circ dX)T\) for ten matrix groups. The noise is a complex Ginibre matrix projected onto \(\mathfrak g\), as the fixed space of commuting isometric involutions, and split into \(\mathfrak p\) and \(\mathfrak k\) parts, so it is \(K\)-invariant by construction. The script checks that the projections are idempotent, that every involution fixes the result, that the exponentials preserve each group's defining form, and that the drift lies in \(\mathfrak p\).

The drift has zero bulk and one spike \(\xi=1.5\), doubled where Kramers degeneracy forces it. We use \(k=2\), \(n=\dim V=200\), \(dt=0.005\) and \(T=200\). The noise strengths are tuned so that \(\lambda_{\mathfrak p}\approx1\) and \(D\approx1,2,4\), and both \(\lambda_{\mathfrak p}\) and \(D\) are then **measured from the noise at the final plane**. The predictions use the measured values:
\[
\gamma_1=\lambda_{\mathfrak p}-\tfrac D2+\max(\tfrac D2,\xi).
\]
\(\gamma_2\) should equal \(\lambda_{\mathfrak p}\), the bulk edge, or \(\gamma_1\) for a doubled spike. The overlap of \(P\) with the spike eigenspace should equal (number of selected directions) \(\times\max(0,1-D/2\xi)\). \(D=4>2\xi\) is subcritical.

The class labels come from the transfer-matrix symmetric-space table as I recall it. The groups themselves are what was simulated. Entries are simulation / prediction.

| Class | Group | \(\gamma_1\), \(D=1\) | \(\gamma_1\), \(D=2\) | \(\gamma_1\), \(D=4\) | \(\gamma_2\), \(D=2\) | overlap \(D=1\) | overlap \(D=2\) | overlap \(D=4\) |
|---|---|---|---|---|---|---|---|---|
| A | U(N,N), unitary DMPK | 2.009/2.006 | 1.505/1.502 | 1.028/1.005 | 1.021/1.013 | 0.668/0.663 | 0.339/0.326 | 0.035/0 |
| AI | U(N,N) with \(T^*=\sigma_xT\sigma_x\), orthogonal DMPK | 1.995/1.998 | 1.495/1.493 | 1.021/0.993 | 1.007/0.994 | 0.671/0.668 | 0.345/0.333 | 0.032/0 |
| AII | U(2N,2N) with Kramers TRS, symplectic DMPK | 1.991/2.004 | 1.521/1.501 | 1.047/0.989 | 1.521/1.501 | 1.338/1.328 | 0.698/0.670 | 0.070/0 |
| D | SO(N,N) | 1.998/2.001 | 1.479/1.497 | 1.026/1.007 | 1.000/1.001 | 0.672/0.666 | 0.345/0.331 | 0.033/0 |
| C | Sp(N,N) | 2.008/1.996 | 1.522/1.493 | 1.033/0.995 | 1.522/1.493 | 1.347/1.339 | 0.701/0.670 | 0.076/0 |
| AIII | GL(N,C), MBM \(\beta=2\) | 2.012/2.005 | 1.490/1.499 | 1.030/1.007 | 1.014/1.003 | 0.667/0.664 | 0.332/0.331 | 0.032/0 |
| BDI | GL(N,R), MBM \(\beta=1\) | 1.999/1.990 | 1.464/1.495 | 1.027/0.983 | 0.996/0.985 | 0.673/0.673 | 0.333/0.340 | 0.035/0 |
| CII | U\(^*\)(2N), MBM \(\beta=4\) | 1.995/2.002 | 1.496/1.497 | 1.051/1.001 | 1.496/1.497 | 1.332/1.331 | 0.669/0.667 | 0.069/0 |
| DIII | SO(n,C) | 1.994/1.997 | 1.505/1.497 | 1.021/0.996 | 1.002/0.997 | 0.671/0.668 | 0.348/0.333 | 0.035/0 |
| CI | Sp(n,C) | 2.005/2.000 | 1.496/1.492 | 1.018/0.999 | 0.995/1.003 | 0.673/0.666 | 0.342/0.326 | 0.033/0 |

**Reading.** In all ten groups:

- The separated exponent follows \(\lambda_{\mathfrak p}-D/2+\xi\) and merges with the bulk at \(D=2\xi\).
- The bulk edge is \(\lambda_{\mathfrak p}\).
- The overlap follows \(1-D/(2\xi)\) per selected direction. Kramers-doubled spikes give \(\gamma_1=\gamma_2\) and twice the overlap.

Deviations are at most about 0.03 in \(\gamma\) and 0.03 in overlap. They are largest in the quaternionic classes, which have half as many independent channels at fixed \(n\).

The subcritical (\(D=4\)) residuals are the expected finite-\(n\) bulk tail. Each direction carries density \(\frac D2/(a_*-s)\) against \(\nu\), and the spike eigenspace has \(\nu_n\)-mass \(\dim E/n\). So the overlap is \(\approx k\dim E\,\frac{D/2}{n(a_*-\xi)}\), which is 0.04 for a simple spike and 0.08 for a doubled one. The observed values are 0.032–0.035 and 0.069–0.076.

Since \(\lambda_{\mathfrak p}\) and \(D\) were measured rather than assumed, the table tests the structure of the theory, not one normalization: the exponent is the stretching rate, minus half the mixing rate, plus the Lagrange multiplier of the maximization in §6.

All three Kramers-doubled classes (AII, C, CII) behave as predicted. So does the orthogonal class AI, where the time-reversal partner of the spike is the spike itself. This is the self-partner case of §7, condition 3, whose selection step was open analytically.
