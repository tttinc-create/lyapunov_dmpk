# Multiplicative Brownian motion with drift in the ten symmetry classes: SDE setup

This note documents the stochastic differential equations used in `simulations/cartan_classes.py`, whose results are in `closure_lemma.md` §9. For each class it gives the group, the noise, the allowed coupling, the plane on which the evolving subspace lives, and the large-\(N\) prediction.

The class labels follow the transfer-matrix symmetric-space table of Hüffmann and of Caselle–Magnea, *as recalled, not checked against the source*. The groups themselves are what was simulated, and each one was verified numerically (§5).

## 1. Common structure

**Space and group.** Let \(V=\mathbb C^n\). \(G\subset GL(V)\) is a closed subgroup with \(G^\dagger=G\), Lie algebra \(\mathfrak g=\mathfrak k\oplus\mathfrak p\) (\(\mathfrak k\) anti-Hermitian, \(\mathfrak p\) Hermitian) and \(K=G\cap U(n)\). Real and quaternionic groups are represented on their complexification.

**SDE.** The Stratonovich equation is
\[
dT=\bigl(S\,dt+\circ\,dX\bigr)T,\qquad T(0)=I_n,\qquad dX=\sigma_{\mathfrak p}\,dX_{\mathfrak p}+\sigma_{\mathfrak k}\,dX_{\mathfrak k},
\]
with a constant drift \(S\in\mathfrak p\). There are two independent noises:

- \(dX_{\mathfrak p}\), the *strain* noise (for transfer matrices, backscattering), which changes volumes;
- \(dX_{\mathfrak k}\), the *rotation* noise (for transfer matrices, forward scattering and random phases), which preserves volumes.

**Noise construction (same for all classes).** \(\mathfrak g\) is the common fixed space of a few commuting real-linear isometric involutions \(\iota_1,\dots,\iota_m\) of \(\mathfrak{gl}(n,\mathbb C)\), listed per class below. Let
\[
\operatorname{Proj}_{\mathfrak g}=\prod_{a}\tfrac12(1+\iota_a),
\qquad dZ_{ij}\ \text{i.i.d. complex Gaussian},\quad \mathbb E|dZ_{ij}|^2=dt/n ,
\]
\[
dY=\operatorname{Proj}_{\mathfrak g}(dZ),\qquad dX_{\mathfrak p}=\tfrac12(dY+dY^\dagger),\qquad dX_{\mathfrak k}=\tfrac12(dY-dY^\dagger).
\]
This gives the isotropic Gaussian on \(\mathfrak p\) and on \(\mathfrak k\) for the Frobenius metric. Each \(\iota_a\) is the differential of a group involution that fixes \(G\), so it commutes with \(\operatorname{Ad}_K\). The Ginibre law and the Hermitian/anti-Hermitian split are \(\operatorname{Ad}_K\)-invariant, so the noise is \(K\)-invariant.

**Normalization by measured rates.** The simulation does not use conventional normalizations. It measures, at the evolving \(k\)-plane \(P=WW^\dagger\) (with \(Q=I-P\)),
\[
\lambda_{\mathfrak p}=\frac{\mathbb E\operatorname{Tr}(P\,dX_{\mathfrak p}Q\,dX_{\mathfrak p})}{k\,dt},\qquad
D=\frac{\operatorname{Tr}\,W^\dagger\mathbb E[dX^\dagger Q\,dX]\,W}{k\,dt}.
\]
\(\lambda_{\mathfrak p}\) is the stretching rate, which comes from the strain noise only. \(D\) is the rate at which the plane is mixed into its complement, which comes from both noises. In every class, \(D=\lambda_{\mathfrak p}\) when \(\sigma_{\mathfrak k}=0\), and \(\sigma_{\mathfrak k}\) adds to \(D\) only. Then \(\sigma_{\mathfrak p}\) is set so that \(\lambda_{\mathfrak p}=1\), and \(\sigma_{\mathfrak k}\) so that \(D\) reaches its target. In the notation of the DMPK note, \(\lambda_{\mathfrak p}=\sigma_H^2\) and \(D=\sigma_H^2+\sigma_A^2\).

**Large-\(N\) prediction (all classes).** Let \(\nu\) be the limiting eigenvalue law of \(S\) (symmetric in the flux and complexified classes), \(b=\sup\operatorname{supp}\nu\), \(G_\nu(z)=\int\nu(ds)/(z-s)\), and \(a_*=G_\nu^{-1}(2/D)\), or \(a_*=b\) if \(G_\nu(b^+)\leq2/D\). Let \(\xi_1\geq\xi_2\geq\dots\) be the outliers of \(S\) above \(b\), counted with multiplicity. Then for fixed \(j\) and fixed \(k\):
\[
\gamma_j\to\lambda_{\mathfrak p}-\frac D2+\max(a_*,\xi_j),\qquad
u_i^\dagger P_k u_i\to\max\Bigl(0,1-\frac D2G_\nu(\xi_i)\Bigr)\quad(i\leq k).
\]
In the Kramers-doubled classes (AII, C, CII), every outlier has even multiplicity. The doubled outlier then gives two equal exponents, and its total overlap is (number of selected directions) \(\times\) the per-direction weight.

**Simulation algorithm.** Each step applies \(e^{S\,dt/2}\,e^{dX}\,e^{S\,dt/2}\) to an \(n\times k\) frame. \(e^{dX}\) is computed by a degree-8 Taylor series, which is a Wong–Zakai, i.e. Stratonovich, discretization. The frame is re-orthonormalized by QR, and \(\gamma_j\) is the time average of \(\log|R_{jj}|/dt\). The overlap is \(\operatorname{Tr}(E^\dagger PE)\), where \(E\) spans the outlier eigenspace of \(S\).

## 2. Flux-preserving (transfer-matrix) classes: A, AI, AII, D, C

The space is \(V=V_+\oplus V_-\), right- and left-moving channels, with flux form \(\Sigma=\operatorname{diag}(I,-I)\). The common involution is
\[
\iota_\Sigma(X)=-\Sigma X^\dagger\Sigma,
\]
whose fixed space is \(X^\dagger\Sigma+\Sigma X=0\). Writing \(X=\begin{pmatrix}\alpha&B\\B'&\beta\end{pmatrix}\), it forces \(B'=B^\dagger\) and \(\alpha,\beta\) anti-Hermitian. So
\[
dX_{\mathfrak p}=\begin{pmatrix}0&dB\\dB^\dagger&0\end{pmatrix}\ \text{(backscattering)},\qquad
dX_{\mathfrak k}=\begin{pmatrix}d\alpha&0\\0&d\beta\end{pmatrix}\ \text{(forward scattering)},\qquad
S=\begin{pmatrix}0&\Xi\\\Xi^\dagger&0\end{pmatrix}.
\]
The singular values \(\pm s_i\) of \(\Xi\) are the eigenvalues of \(S\), so \(\nu\) is the symmetrized singular-value law of \(\Xi\). The evolving plane is *isotropic*, \(W^\dagger\Sigma W=0\), with \(k\leq\dim V_+\).

The classes differ by the additional symmetry:

| Class | \(n\) | Extra involution | Resulting constraints | \(K\) | Allowed \(\Xi\) | Group |
|---|---|---|---|---|---|---|
| A | \(2N\) | none | \(dB\) complex Ginibre; \(d\alpha,d\beta\) independent in \(\mathfrak u(N)\) | \(U(N)\times U(N)\) | any complex | \(U(N,N)\) |
| AI | \(2N\) | \(\iota_{\mathcal T}(X)=\sigma_x\bar X\sigma_x\) (\(\sigma_x\) swaps \(V_\pm\)) | \(dB=dB^{\mathsf T}\); \(d\beta=\overline{d\alpha}\) | \(\{\operatorname{diag}(u,\bar u)\}\cong U(N)\) | complex symmetric | \(U(N,N)\cap\{T^*=\sigma_xT\sigma_x\}\cong Sp(2N,\mathbb R)\) |
| AII | \(4N\) | \(\iota_{\mathcal K}(X)=\mathcal K^{-1}\bar X\mathcal K\), \(\mathcal K=\begin{pmatrix}0&J\\J&0\end{pmatrix}\) | \(dB=J\,dB^{\mathsf T}J^{\mathsf T}\) (self-dual); \(d\beta=J\,\overline{d\alpha}\,J^{\mathsf T}\) | \(\cong U(2N)\) | self-dual, \(\Xi=J\Xi^{\mathsf T}J^{\mathsf T}\) (Kramers-degenerate) | \(\cong SO^*(4N)\) |
| D | \(2N\) | \(\iota_{\mathbb R}(X)=\bar X\) | \(dB\) real; \(d\alpha,d\beta\) independent in \(\mathfrak{so}(N)\) | \(SO(N)\times SO(N)\) | real | \(SO(N,N)\) |
| C | \(4N\) | \(\iota_{\mathbb H}(X)=\mathcal J^{-1}\bar X\mathcal J\), \(\mathcal J=\operatorname{diag}(J,J)\) | \(dB\) quaternion-real; \(d\alpha,d\beta\) independent in \(\mathfrak{sp}(N)\) | \(Sp(N)\times Sp(N)\) | quaternion-real (Kramers-degenerate) | \(Sp(N,N)\) |

Here \(J=I_N\otimes\begin{pmatrix}0&1\\-1&0\end{pmatrix}\) is real with \(J^2=-1\).

- **AI** is the orthogonal DMPK class (time-reversal symmetric, no spin–orbit). The time-reversal condition \(T^*=\sigma_xT\sigma_x\) gives \(\bar X=\sigma_xX\sigma_x\), i.e. \(B=B^{\mathsf T}\) and \(\beta=\bar\alpha\).
- **AII** is the symplectic DMPK class. Its condition is \(\bar X=\mathcal KX\mathcal K^{-1}\), with \(\mathcal K^2=-1\).
- **D and C** are the Bogoliubov–de Gennes classes without spin-rotation symmetry and with it, as I recall the table. Their channel structure is real or quaternionic.

**Hypotheses of the closure lemma.**

- (B1) holds with \(\kappa_\pm=\frac12\), from \(W^\dagger\Sigma W=0\).
- (B2) holds because the two sectors' forward-scattering blocks have equal strength. In AI and AII this is automatic, since \(d\beta\) is determined by \(d\alpha\). In A, D and C it is a modeling choice (see `closure_lemma.md` §5.4 for what fails otherwise).
- (N) holds by Wick's theorem. The extra pairings from \(dB=dB^{\mathsf T}\), self-duality or quaternionic structure produce \(Y^{\mathsf T}\)- or \(JY^{\mathsf T}J\)-type terms, which are \(O(1/N)\).

**Drift used in the simulations.**

- A, AI, D: \(\Xi=\operatorname{diag}(\xi,0,\dots,0)\).
- AII, C: \(\Xi=\operatorname{diag}(\xi,\xi,0,\dots,0)\), one Kramers pair.

## 3. Chiral classes = the MBM model: AIII, BDI, CII

These classes have no flux form. \(V\) is irreducible under \(K\), so there is one block, and the plane ranges over the full Grassmannian. The drift \(S\) is any Hermitian matrix in \(\mathfrak p\), and \(\nu\) is its eigenvalue law, which need not be symmetric. This is exactly the model of the MBM paper. In the transfer-matrix table, these spaces are the chiral classes, as I recall it.

| Class | \(n\) | Involution | \(dX_{\mathfrak p}\) | \(dX_{\mathfrak k}\) | \(K\) | Allowed \(S\) | Group |
|---|---|---|---|---|---|---|---|
| AIII | \(N\) | none | GUE | \(i\,\)GUE | \(U(N)\) | Hermitian | \(GL(N,\mathbb C)\) (MBM \(\beta=2\)) |
| BDI | \(N\) | \(\bar X\) | GOE | real antisymmetric | \(O(N)\) | real symmetric | \(GL(N,\mathbb R)\) (MBM \(\beta=1\)) |
| CII | \(2N\) | \(J^{-1}\bar XJ\) | GSE (quaternion self-dual) | \(\mathfrak{sp}(N)\) | \(Sp(N)\) | quaternion self-dual Hermitian (Kramers-degenerate) | \(U^*(2N)=GL(N,\mathbb H)\) (MBM \(\beta=4\)) |

(B1) and (B2) are automatic here: with a single block, \(\kappa=1\), and \(\mathbb E[dX^2]\) commutes with an irreducible \(K\), so it is a scalar by Schur's lemma.

**Drift used in the simulations.**

- AIII, BDI: \(S=\operatorname{diag}(\xi,0,\dots,0)\).
- CII: \(S=\operatorname{diag}(\xi,\xi,0,\dots,0)\).

## 4. Complexified classes: DIII, CI

Here \(G=G_c^{\mathbb C}\) is the complexification of a compact group \(G_c\), \(K=G_c\), and \(\mathfrak p=i\,\mathfrak g_c\). \(V\) is irreducible under \(K\), and the spectrum of every element of \(\mathfrak p\) is symmetric, \(\pm s\).

| Class | \(n\) | Involution | \(dX_{\mathfrak p}\) | \(dX_{\mathfrak k}\) | Allowed \(S\) | Group, and the form the plane is isotropic for |
|---|---|---|---|---|---|---|
| DIII | \(n\) even | \(-X^{\mathsf T}\) | \(i\times\) real antisymmetric | real antisymmetric | \(S=iA\), \(A\) real antisymmetric | \(SO(n,\mathbb C)\); plane isotropic for \(x^{\mathsf T}y\) |
| CI | \(n\) even | \(JX^{\mathsf T}J\) | Hermitian part of \(\mathfrak{sp}(n,\mathbb C)\) | \(\mathfrak{sp}(n/2)\) (compact) | \(S=JS^{\mathsf T}J\), Hermitian | \(Sp(n,\mathbb C)\); plane isotropic for \(x^{\mathsf T}Jy\) |

The "partner" of an outlier eigenvector \(u\) is \(\bar u\), which is an eigenvector with eigenvalue \(-\xi\). This is the analogue of \(\Sigma u\) in the flux classes, so the selection step's leakage is controlled in the same way.

**Drift used in the simulations.**

- DIII: \(S=i\xi(E_{12}-E_{21})\), with eigenvalues \(\pm\xi\).
- CI: \(S=\operatorname{diag}(\xi,-\xi,0,\dots,0)\) on a \(J\)-pair.

## 5. Checks built into the simulation

For every class, `cartan_classes.py` and the checks run with it verify:

- \(\operatorname{Proj}_{\mathfrak g}\) is idempotent, and every involution fixes its output, which confirms that the involutions commute on \(\mathfrak{gl}\);
- \(dX_{\mathfrak p}\) and \(dX_{\mathfrak k}\) both lie in \(\mathfrak g\);
- \(e^{X}\) preserves the defining form of the group to \(10^{-14}\): \(T^\dagger\Sigma T=\Sigma\), reality, \(T^{\mathsf T}T=I\), or \(T^{\mathsf T}JT=J\), as appropriate;
- the drift satisfies \(S\in\mathfrak p\), with the stated spectrum.

The results for \(n=200\), \(k=2\), \(\xi=1.5\) and \(D\in\{1,2,4\}\) are tabulated in `closure_lemma.md` §9. All ten classes agree with the prediction of §1 to about 0.03.

## 6. Parameters used in the simulations

| Quantity | Value |
|---|---|
| dimension \(n\) | 200 (so \(N=100\) for A, AI, D; \(N=50\) Kramers channels per sector for AII, C) |
| rank \(k\) | 2 |
| spike \(\xi\) | 1.5, with zero bulk, so \(\nu=\delta_0\), \(a_*=D/2\), \(D_c=2\xi=3\) |
| \(\lambda_{\mathfrak p}\) | \(\approx1\) (tuned, then measured) |
| \(D\) | \(\approx1,2,4\) (tuned, then measured) |
| \(dt,\ T,\ \)burn-in | \(0.005,\ 200,\ 40\) |
