# The bottom exponent γ_N in coherent DMPK

*Companion to `dmpk_lyapunov_phase_transition.md`. Unitary class A, notation as there:*
*dT = (S dt + ∘dℋ + ∘d𝒜) T on U(N,N), S = [[0,Ξ],[Ξ†,0]], D = σ_H² + σ_A², σ_H² = 1/ℓ.*

The top-exponent theory follows a k-plane with k fixed while N → ∞. The smallest positive
exponent γ_N lives at the other end, k = N, where the flow (5.5) of the main note says nothing.
γ_N controls transport: ⟨ln g⟩ ≈ −2γ_N L at long distance, so ξ_loc = 1/γ_N.

## 0. Summary

| statement | status |
|---|---|
| At k = N the plane is the graph of a unitary U (reflection matrix of a semi-infinite guide). U obeys a closed gradient SDE on U(N). | exact, derived |
| Its stationary law is the Brezin–Gross–Witten measure π(U) ∝ exp((2N/D) Re Tr ΞU), at every N. | exact, checked numerically |
| Γ_N = Σ_j γ_j = σ_H² N/2 + ⟨Re Tr ΞU⟩_BGW, so −(1/L)⟨ln det t†t⟩ → 2Γ_N. | exact; large N from Brezin–Gross, checked |
| γ_N = O(1) (ξ_loc independent of N) iff Brezin–Gross is in its weak phase c = 0, i.e. ∫ dν(ξ)/\|ξ\| ≤ 2/D. Otherwise γ_N = κ/N. | conjecture, supported numerically |
| Ξ = ξ₀I: **γ_N → √(ξ₀(ξ₀ − D/2))** for ξ₀ > D/2, and 0 below (§7). | derived at large N (closure assumed); matches numerics to ≈1% |
| 2γ_N is the synchronisation rate of the reflection matrix; γ_j = DMPK ladder + E Re⟨f_j,ΞUf_j⟩ (§6). | exact |
| Ξ = ξ₀I, finite N: γ₁ = σ_H²(1 − 1/2N) + (D/4N) t∂_t ln ₁F₂(N − ½; N, N; 4N²t²), t = ξ₀/D (§8–9). | stationary density found; verified to order t⁹ |
| Ξ = ξ₀I, finite N, all k: Grabsch-type stationary law and 𝒵_{N,k} (§9). | conjecture; k = 2 matches exact series |
| General Ξ: γ_N → g with ∫dν₊ ξ/(ξ² − g²) = 2/D; weights (D/2)ν/(\|s\| − g sgn s); bottom-edge transition γ_N = min(g_*, ξ_o) (§10). | conjecture; confirmed numerically on two-level, one-weak-channel and continuous (uniform, semicircle) Ξ |
| A derivation of §10; the 1/N coefficient κ in the gapless phase. | open |

So γ_N *is* determined by Ξ, but through its whole singular-value law ν, and through a
different functional from the top exponent. Top: G_ν(b+) = ∫dν/(b−ξ) vs 2/D (condensation at the
edge). Bottom: ∫dν/|ξ| vs 2/D (the same resolvent at the centre).

## 1. Lagrangian reduction

The span of the N growing directions of T is a maximal isotropic (Lagrangian) plane for
Σ = diag(I, −I). Every such plane is a graph, {(a, Ua)}, U ∈ U(N), and T acts by the Möbius map

  U ↦ (T₂₁ + T₂₂U)(T₁₁ + T₁₂U)⁻¹.

U is the reflection matrix of the semi-infinite sample in the flux basis. At Ξ = 0 its stationary
law is Haar (CUE), the standard semi-infinite DMPK result.

**SDE for U.** Insert dT₁₂ = Ξdt + dB, dT₂₁ = Ξ†dt + dB†, dT₁₁ = dα, dT₂₂ = dβ (Stratonovich):

  dU = (Ξ† − UΞU) dt + U[(U†dB† − dB U) + (U†dβ U − dα)].

* Drift: Ξ† − UΞU = 2∇f(U) for f = Re Tr ΞU, with the bi-invariant metric Re Tr X†Y.
* Noise: dB U is Ginibre and independent of U, so U†dB† − dBU is an isotropic anti-Hermitian
  Gaussian with variance 2σ_H²/N per entry. Forward scattering adds 2σ_A²/N. Together this is
  Brownian motion on U(N) with rate 2D/N.

A gradient flow plus isotropic noise has a Gibbs stationary law:

  **π(U) ∝ exp((2N/D) Re Tr ΞU) dU** (exact, finite N).

This is the BGW / unitary-matrix model with external field Ξ/D. For Ξ = ξ₀I it is the GWW
model with 't Hooft coupling λ = D/ξ₀, which has a third-order transition at **ξ₀ = D/2**.

**Reduced cocycle.** The growth inside the plane is carried by A = T₁₁ + T₁₂U ∈ GL(N,C):

  dA = [σ_H²/2 + ΞU] A dt + (dB U + dα) A (Stratonovich drift shown).

The shift σ_H²/2 comes from the correlation between the dB in A and the dB driving U. The
positive exponents γ₁ ≥ … ≥ γ_N of T are exactly the exponents of A. At Ξ = 0 this reproduces
DMPK.

## 2. The sum rule Γ_N

Taking the trace of the drift of A gives Γ_N = σ_H²N/2 + ⟨Re Tr ΞU⟩_π. Large N (Brezin–Gross),
with a_i = ξ_i/D, x_i = a_i², s_i = √(x_i + c):

  F = (2/N)Σ s_i − (1/2N²)Σ_ij ln(s_i+s_j) − c − 3/4,
  c = 0 if (1/N)Σ 1/a_i ≤ 2 (weak), else (1/N)Σ 1/s_i = 2 (strong),

  ⟨Re Tr ΞU⟩/N = (D/2) dF/dt under a → t·a.

* Ξ = ξ₀I: ⟨Re Tr ΞU⟩/N = ξ₀²/D (ξ₀ ≤ D/2), or ξ₀ − D/4 (ξ₀ ≥ D/2).
* Non-uniform Ξ: the strong phase is **not** simply Tr Ξ†Ξ/(ND). That is what I got wrong for
  the half-coupled case at first.

Checks at D = σ_H² = 1, σ_A = 0. In the table:
- BG: Brezin–Gross at N = ∞;
- Gibbs MC: Metropolis on π, N = 16 / 32 / 64;
- SDE: the full U(N,N) simulation, N = 16 / 32 / 64.

| Ξ | BG (N=∞) | Gibbs MC | SDE: Γ_N/N − ½ |
|---|---|---|---|
| 0 | 0 | – | 0.030, 0.017, 0.009 |
| 0.5 I | 0.25 | – | 0.272, 0.259, 0.255 |
| I | 0.75 | 0.752, 0.751, 0.749 | 0.771, 0.757, 0.755 |
| 2 I | 1.75 | – | 1.771, 1.756, 1.755 |
| 2·diag(I_{N/2}, 0) | 0.8214 (c = 0.081) | 0.822, 0.821, 0.822 | 0.844, 0.830, 0.827 |

The SDE carries an extra ≈ 0.5/N offset in every row, already visible at Ξ = 0. It is a
finite-N normalisation of λ_p versus σ_H², not a failure of the Gibbs law.

Transport meaning: Σ_j ln T_j ≈ −2LΓ_N, so the decay of det t†t is known exactly. Only the
*smallest* term in that sum needs more than BGW.

## 3. γ_N: numerics

The data come from `simulations/bottom_exponent.py` (full spectrum by QR, dt = 0.01,
T = 2000/1500/1000). Cases Ξ = ξ₀ I, plus the half-coupled case; D = 1.

γ_N at N = 16 / 32 / 64 (± ≈ 0.004):

| ξ₀ | BG phase | γ_N | N·γ_N | verdict |
|---|---|---|---|---|
| 0 | strong | 0.034, 0.018, 0.009 | 0.55, 0.59, 0.57 | gapless, DMPK |
| 0.25 | strong | 0.035, 0.019, 0.009 | 0.55, 0.61, 0.59 | gapless |
| 0.4 | strong (near crit.) | 0.060, 0.030, 0.021 | 0.96, 0.96, 1.33±0.24 | gapless? still in critical window |
| 0.5 | critical | 0.096, 0.085, 0.067 | 1.5, 2.7, 4.3 | crossover |
| 0.75 | weak | 0.435, 0.440, 0.434 | – | **gapped** |
| 1 | weak | 0.716, 0.717, 0.710 | – | **gapped** |
| 2 | weak | 1.745, 1.746, 1.734 | – | **gapped** |
| half, ξ=2 | strong (c=0.08) | 0.035, 0.019, 0.007 | 0.55, 0.60, 0.46 | gapless |

The GWW critical window is |ξ₀ − D/2| ≲ N^{−2/3} (≈ 0.06 at N = 64), so ξ₀ = 0.4 is not yet
asymptotic. ξ₀ = 0.25 and 0.75 are outside it and are unambiguous. The top exponent γ₁ matches the main-note formula in all cases (N = 64: within 0.01).

The half-coupled spectrum splits into two bands: a DMPK-like band [0, ≈0.55] from the uncoupled
channels, and a Bragg band [≈2.1, 2.65].

## 4. Theory of the two phases

**Gap criterion (conjecture).** γ_N stays O(1) as N → ∞ iff BGW is in its weak phase:

  c = 0 ⇔ ∫ dν(ξ)/|ξ| ≤ 2/D.

In the weak phase the eigenphases of U (the reflection phases) have a gap around −1, so U is
"locked" near the polar factor of Ξ†. In the strong phase they cover the circle.

* Any finite fraction of uncoupled or weakly coupled channels (mass of ν near 0) makes the
  integral large. Those channels then form a gapless DMPK band, as in the half case.
* Heuristic: with U locked, every direction feels a drift of order Re(ΞU) > 0. With phases
  near −1 present, some directions feel a negative drift. The bottom exponent of a U(N,N)
  cocycle cannot go negative, so it is pinned at the 1/N level spacing.
* The naive static version of this ("γ_N > 0 iff min Re spec(ΞU) > 0") is **wrong**. At
  ξ₀ = 0.75 the GWW support reaches Re e^{iθ} = 1 − D/ξ₀ < 0, yet γ_N ≈ 0.44. The motion
  of U matters. This is the same lesson as at the top: the static-U mean field misses the
  exact a_* by 0.02–0.07.

**Deep weak phase (ξ₀ ≫ D).** Here U ≈ I plus small fluctuations, and A is approximately
e^{⟨Re Tr ΞU⟩t/N} times Brownian motion on GL(N,C). The latter has an equally spaced spectrum
of width σ_H². Hence

  γ_j ≈ ⟨Re Tr ΞU⟩/N + σ_H²(1 − (j − ½)/N), and γ_N ≈ ξ₀ − D/4.

The next order is fixed by matching the exact top exponent, γ₁ = σ_H² − D/4 + √(ξ₀² + D²/16).
The spectrum is symmetric about its mean to O(10⁻²) in the deep phases (rms asymmetry
0.004–0.01). Assuming the symmetry:

  γ_N ≈ 2Γ_N/N − γ₁ = 2ξ₀ − D/4 − √(ξ₀² + D²/16) = ξ₀ − D/4 − D²/(32ξ₀) + …

This gives 0.719 at ξ₀ = 1 and 1.734 at ξ₀ = 2, against observed 0.710–0.717 and 1.734. The
symmetry is **not** exact: at ξ₀ = 0.4–0.5 the asymmetry is 0.06–0.13 and does not shrink with
N. Treat the formula as the large-ξ₀ asymptotics only.

Physically, the Bragg stop band survives disorder. The bulk transmission decay rate per channel
is ξ₀ times the GWW Wilson loop W(λ = D/ξ₀) = 1 − λ/4. The localisation length is
N-independent, unlike DMPK's ξ_loc ≈ 2Nℓ.

**Strong phase.** γ_N = κ(ν, D)/N. κ = ½ at Ξ = 0 (DMPK, ξ_loc = 2Nℓ); at ξ₀ = 0.25 it is
still ≈ 0.6 (no measurable change). Near the transition finite-N data grow (ξ₀ = 0.4: 0.96 →
1.33; ξ₀ = 0.5: N·γ_N = 1.5, 2.7, 4.3), consistent with a critical crossover. Guessed closed forms
(e.g. ½/√(1 − 4ξ₀²/D²)) do not fit within errors. κ is open.

## 5. Why the top-exponent method does not reach γ_N, and what replaces it

* The flow (5.5) closes for k/N → 0. At k = N the plane has O(N²) degrees of freedom, and the
  O(k/N) diffusion mismatch of the main note is O(1).
* What replaces it is the special geometry at k = N. The Lagrangian Grassmannian of U(N,N) is
  the group U(N) itself. The drift S becomes a gradient there, and the noise becomes
  bi-invariant. This is why an exact Gibbs law exists at k = N and at no intermediate k.
* γ_N = Γ_N − Γ_{N−1} needs one step below Lagrangian: the pair (U, y), with y the least
  expanded direction of A, i.e. the top direction of A^{−†}. That is a k = 1 problem for
  A^{−†}, but in a random environment U that is correlated with the noise. No closure is known.

## 6. From the Gibbs law to γ_N: the tangent cocycle

**Lemma (derivative of the Möbius action).** Let U' = (T₂₁+T₂₂U)A⁻¹ with A = T₁₁+T₁₂U and
T ∈ U(N,N). Then T₂₂ − U'T₁₂ = U'A^{−†}U†. For the left-trivialised tangent X = U†δU this gives

  X' = A^{−†} X A⁻¹.

*Proof.* Perturbing U'A = T₂₁+T₂₂U gives δU' = (T₂₂ − U'T₁₂) δU A⁻¹. Then expand
(U'A)†(T₂₂ − U'T₁₂) and use the U(N,N) relations T₁₁†T₁₂ = T₂₁†T₂₂ and
T₂₂†T₂₂ − T₁₂†T₁₂ = I. The result is U†. ∎

So the reflection-matrix process U(t), viewed as a random dynamical system on U(N) (all initial
conditions driven by the same disorder), has Lyapunov spectrum {−(γ_i + γ_j)}. This gives two
consequences:

* **Γ_N is a Liouville quantity.** The sum of the flow exponents is −2NΓ_N, and it equals
  E_π[divergence]. The drift 2∇ Re Tr ΞU has divergence 2Δ Re Tr ΞU = −2N Re Tr ΞU, because
  matrix elements of U are Laplacian eigenfunctions on U(N). So a **one-point** average under π
  suffices. That is why the Gibbs law gives Γ_N.
* **2γ_N is the slowest contraction rate.** It is the rate at which two reflection matrices
  driven by the same disorder synchronise: how fast the semi-infinite guide forgets its far
  boundary condition. This is a **two-point** (tangent) property and is not contained in π.
  The top tangent direction is X ∝ i yy†, where y is the least-expanded direction of A.

**Exact flag formula.** Each Oseledets/QR flag vector f_j of A inside the Lagrangian plane
satisfies

  γ_j = σ_H²(2N − 2j + 1)/(2N) + E Re⟨f_j, ΞU f_j⟩.

The noise dBU + dα is isotropic given the past, so the Itô terms do not depend on the flag. They
are the DMPK ladder. Summing over j gives back Γ_N, because Σ_j⟨f_j,ΞUf_j⟩ = Tr ΞU for any
orthonormal flag. So the flag drops out only at k = N. For the bottom:

  **γ_N = σ_H²/(2N) + E Re⟨y, ΞU y⟩**, with y = f_N.

γ_N therefore needs the conditional law of y given U, not just π(U).

Numerical check, `simulations/flag_check.py` (N = 32, T = 400): γ_j − E Re⟨f_j,ΞUf_j⟩ is
independent of ξ₀ within noise, for j = 1 and j = N, at ξ₀ = 0, 0.25, 0.75, 1.

**Where y sits in U's spectrum (Ξ = ξ₀I).** Let μ_y = Σ_a |⟨a|y⟩|² δ_{θ_a}, with e^{iθ_a} the
eigenvalues of U and |a⟩ its eigenvectors; then Re⟨y,ΞUy⟩ = ξ₀∫cos θ dμ_y.

* Strong phase (ξ₀ = 0.25): μ_y is **uniform on the circle**, even though the eigenvalue density
  of U is ρ = (1 + 2ξ₀cos θ/D)/2π. The measured ratio μ_y/ρ is 0.70 … 1.82, against
  1/(1 + 0.5 cos θ) = 0.67 … 1.96 at the bin centres. Hence ⟨y,Uy⟩ ≈ 0 (measured 0.0045), and
  γ_N = O(1/N).
* Weak phase: ρ has a hole around θ = π, so the uniform measure is not available. μ_y is tilted
  toward the edges of the support but keeps ∫cos θ dμ_y > 0, which gives a gap.

**Why uniform: transport cancels selection.** Under the drift, an eigenphase moves with
v(θ) = −2ξ₀ sin θ. Under A^{−†}, y's weight on eigenvector a grows at rate −2ξ₀ cos θ_a = v'(θ_a).
So for a weight carried along with its eigenvalue, ∂_t μ + ∂_θ(vμ) = (v' − ⟨v'⟩_μ)μ, and the
uniform measure is stationary.

This is the tangent lemma restricted to the eigenvalue directions. It is exactly what the
static-U picture misses: y does go toward θ ≈ π, but those eigenvalues leave π at a rate that
cancels the selection gain.

The next section turns this into a closed large-N equation and solves it.

## 7. Large-N solution for Ξ = ξ₀I: the measure flow for the bottom direction

Level of rigour: the same as the main note's large-N proof. Traces (1/N)Tr f(U) are replaced by
their GWW values, and ⟨y, f(U) y⟩ is treated as self-averaging.

**Itô equations.** Here b is the unnormalised bottom vector (b = A^{−†}b₀, y = b/|b|):

  dU = [ξ₀(1 − U²) − D U] dt + (dB† − U dB U) + (dβ U − U dα),
  db = −(ξ₀U† + D/2) b dt − (U†dB† − dα) b.

**Resolvents.** R = (z − U)⁻¹, g(z) = (1/N)Tr R, G(z) = ⟨y, R y⟩ = ∫dμ_y(θ)/(z − e^{iθ}),
m = ⟨y,Uy⟩ (real by θ → −θ symmetry). Itô's formula for ⟨b,Rb⟩ has four groups of terms:

| source | contribution (|b| = 1) |
|---|---|
| drift of b | −D G − ξ₀⟨y,(U+U†)R y⟩ |
| ⟨db, R db⟩ | + D g |
| ⟨b, dR b⟩ | ξ₀⟨y,R(1−U²)R y⟩ − D⟨y,RUR y⟩ − 2D(zg−1)⟨y,RUR y⟩ |
| cross ⟨db,dR b⟩ + c.c. | − D(zg−1)G + D g⟨y,RU y⟩ |

The "mutation" term Dg cancels. After normalising (rate −2ξ₀m), the D-terms collapse to a
single product:

  ∂_t G = D(2zg − 1)·∂_z(zG) + ξ₀[(z² − 1)G′ + (z − 1/z)G − m/z + 2mG].

The ξ₀ bracket is exactly "transport by v = −2ξ₀ sin θ, plus selection v′, minus its mean" (§6).
The same computation for g gives the GWW loop equation, with λ = D/ξ₀ and u = zg:

  λu² + (z − 1/z − λ)u − (z + W) = 0, W = ⟨Tr U⟩/N.

Hence D(2zg − 1) = ξ₀[−(z − 1/z) + √Δ], with Δ = (z − 1/z − λ)² + 4λ(z + W).

**Stationary equation.** With H = zG (so H → 1 at ∞) everything combines into

  **√Δ · H′ = (m/z)(1 − 2H).**

**Strong phase (ξ₀ ≤ D/2).** z√Δ = z² + λz + 1 = (z − z₀)(z − 1/z₀), with z₀ < −1. For
K = 1 − 2H the solution is K ∝ [(z − z₀)/(z − 1/z₀)]^q, q = 2m/(1/z₀ − z₀). G must be
analytic at z₀, which lies outside the unit circle, so q ∈ {0, 1, 2, …}. The case q = 1
gives a non-positive measure (K winds around 0 on the circle, so Re K changes sign), and
larger q fails the same way or needs |m| > 1. So m = 0, H ≡ 1: **μ_y is uniform, and γ_N → 0.**

**Weak phase (ξ₀ > D/2).** z√Δ = (z + 1)s(z), with s = √((z − e^{iθ_c})(z − e^{−iθ_c})) and
cos(θ_c/2) = √(1 − D/2ξ₀) =: m_c. μ_y is supported on the arc, so G is one analytic function
on ℂ minus the arc, with H(0) = 0. Integrating,

  K = −[(m_c(1 − z) + s)/((1 − m_c)(z + 1))]^{m/m_c}.

The bracket has a simple zero at z = −1, and it changes sign between ∞ and 0. Analyticity at
z = −1 together with K(∞) = −1, K(0) = +1 forces m/m_c to be an odd positive integer;
m/m_c = 1 is the solution with a positive density. Therefore

  **m = √(1 − D/(2ξ₀)), γ_N → √(ξ₀(ξ₀ − D/2)),**

  μ_y(θ) ∝ √(sin²(θ_c/2) − sin²(θ/2)) / cos(θ/2) ∝ ρ_GWW(θ)/cos²(θ/2).

The gap opens as a square root at the GWW transition. For ξ₀ ≫ D it expands as
ξ₀ − D/4 − D²/(32ξ₀), the asymptotics of §4.

**Calibration on the top exponent.** For f₁ only the selection sign flips, giving
√Δ H′ + (2 + 2/z² − 2m/z)H = 2 − m/z. Expanding at z = ∞, the order z⁻² gives 2m² + λm − 2 = 0,
so ξ₀m = √(ξ₀² + D²/16) − D/4 = a_* − D/2. This is the exact top result of the main note, in
both phases. The same flow gives both ends of the spectrum.

**Checks.** D = 1. γ_N values are at N = 16 / 32 / 64; the μ_y/ρ rows are at N = 32
(`flag_check.py`).

| quantity | predicted | measured |
|---|---|---|
| γ_N, ξ₀ = 0.55 (inside the critical window) | 0.1658 | 0.183, 0.182, 0.186 |
| γ_N, ξ₀ = 0.6 | 0.2449 | 0.242, 0.251, 0.251 |
| γ_N, ξ₀ = 1.5 | 1.2247 | 1.235, 1.235, 1.228 |
| γ_N, ξ₀ = 0.75 | 0.4330 | 0.435, 0.440, 0.434 |
| γ_N, ξ₀ = 1 | 0.7071 | 0.716, 0.717, 0.710 |
| γ_N, ξ₀ = 2 | 1.7321 | 1.745, 1.746, 1.734 |
| μ_y/ρ, ξ₀ = 0.25 (8 bins in \|θ\|) | 0.66 0.69 0.77 0.89 1.09 1.36 1.68 1.93 | 0.70 0.73 0.80 0.91 1.07 1.31 1.61 1.82 |
| μ_y/ρ, ξ₀ = 1 (4 bins) | 0.84 0.91 1.07 1.40 | 0.86 0.92 1.07 1.34 |

Statistical errors are ±0.003–0.007. At ξ₀ = 0.55 the measured value sits 0.02 above the
prediction and does not move between N = 16 and 64. The critical point itself converges
slowly (ξ₀ = 0.5: 0.096, 0.085, 0.067 against a limit of 0), so this is plausibly finite-N
rounding of the square-root onset, but it is **not confirmed**; N ≥ 128 near the transition
would settle it.

**What is still missing for a theorem.**

1. Justifying the closure: concentration of (1/N)Tr R and of ⟨y,Ry⟩, and exchange of N → ∞
   with t → ∞. This is the same gap as in the main note.
2. Uniqueness of the stationary solution among positive measures is argued above but not
   written as a lemma (odd integer exponents ≥ 3 need to be excluded in general).
3. A soft rigorous bound is already available for ξ₀ > D: γ_N ≥ ξ₀E[min_a cos θ_a] → ξ₀ − D,
   since U's eigenvalues stay in the GWW arc up to probability e^{−cN}.
4. General Ξ: ΞU is not normal, and the resolvent of U no longer closes. The natural object is
   ⟨y, (z − ΞU)⁻¹y⟩ or a two-variable resolvent. The conjectured criterion ∫dν/|ξ| ≤ 2/D is
   untested beyond the half-coupled case.
5. The 1/N coefficient κ in the strong phase requires the next order of the same equation.

## 8. Block method (after Grabsch) and an exact finite-N top exponent

**Dictionary with Grabsch, arXiv:2611.34455.** His Riccati matrix Z ↔ our U; his QR factor Q ↔
our flag F; his Y = Q†ZQ ↔ our Y = F†UF, with γ_k = ladder + ξ₀⟨Re Y_kk⟩ (§6). As in his case
the law of Y is not known, but the first k columns of Y, C = (X₁; X₂), form a closed process
when Ξ = ξ₀I. With only the inter-block rotation removed, the drift is

  ∂X₁ = ξ₀(1 − X₁² + X₂†X₂), ∂X₂ = −2ξ₀X₂X₁, X₁†X₁ + X₂†X₂ = 1.

This is his (16) with −E → ξ₀, on a compact (Stiefel) manifold. Γ_k = ladder + ξ₀⟨Re Tr X₁⟩.

**Why Gibbs only at k = N.** The drift is the gradient of ⟨S, ·⟩ for a metric that weights the
root space α by 1/α(H′), with H′ = (1,…,1,0,…,0) (k ones) labelling the k-plane orbit. The
K-invariant noise weights all root spaces equally. For isotropic k-planes of U(N,N) the tangent
roots have α(H′) ∈ {1, 2}: the k² directions inside the block are twice as hot as the 4k(N−k)
others. At k = N only the value 2 occurs, so the law is Gibbs (BGW). For GL(N) Grassmannians
only the value 1 occurs, which is why the MBM paper has a Gibbs law at every k. Grabsch's
TΔ_{X₁} + (T/2)Δ_{X₂} is the same 2 : 1 structure.

**k = 1 exactly.** x = ⟨f₁,Uf₁⟩ is a closed diffusion in the unit disk (Itô, any σ_A):

  dx = [ξ₀(2 − x² − |x|²) − D x] dt + dη, E|dη|² = (2D/N) dt, E dη² = −(2D/N) x² dt.

Only D enters. The radial noise variance is (D/N)(1 − r²) and the tangential one (D/N)(1 + r²),
so the process is not reversible. For a density P with respect to the Haar weight
(1 − |x|²)^{N−2} the stationary equation is

  L₀P − ξ₀[(2 − x² − |x|²)∂P + c.c.] + 2(2N − 1)ξ₀ Re(x) P = 0,
  L₀ = (2D/N)∂∂̄ − D(x∂ + x̄∂̄) − (D/N)(x²∂² + x̄²∂̄²).

Checks of this equation: Haar is stationary at ξ₀ = 0; N = 1 gives the Bessel ratio I₁/I₀;
N → ∞ gives the main-note value.

**Result (conjecture, identified from exact series).** With t = ξ₀/D and m = E Re x,

  **m = (1/4N) ∂_t ln 𝒵_{N,1}(t), 𝒵_{N,1} = ₁F₂(N − ½; N, N; 4N²t²),**

  **γ₁ = σ_H²(1 − 1/2N) + (D/4N) t ∂_t ln ₁F₂(N − ½; N, N; 4N²t²).**

How it was found: perturbation theory in ξ₀ on monomials, in exact rational arithmetic
(`simulations/k1_series.py`). The coefficients of exp(4N∫m dt) = Σ z_n t^{2n} satisfy
z_n/z_{n−1} = 2N²(2N + 2n − 3)/(n(N + n − 1)²) for n ≤ 6 and N ≤ 12
(`k1_fit_ratios.py`). The closed form then matches the series to order t¹¹ for N = 2, 3, 7.

Further checks (`k1_check.py`):

* N = 1: ₁F₂(½; 1, 1; 4t²) = I₀(2t)², so m = I₁(2t)/I₀(2t), the k = N = 1 Gibbs value.
* N → ∞: m → √(1 + 1/16t²) − 1/4t. At t = 1: 0.7792, 0.7804, 0.7807, 0.78075 for
  N = 16, 64, 256, 1024, against 0.78078.
* Simulations: agreement at the 0.01–0.02 level for N = 16–64, which is the simulation's
  accuracy; not a sharp test.

**Structure.** ₁F₂(N − ½; N, N; z) is a Beta(N − ½, ½) average over s of ₀F₁(; N; zs), and
₀F₁(; N; ·) is the average of exp(c Re x) over the sphere S^{2N−1}. So 𝒵_{N,1} is a single
integral over an auxiliary variable of a Bessel function: the same shape as Grabsch's
𝒵_{N,k}. The natural normalisation is Γ_k = ladder + (D/4N) t∂_t ln 𝒵_{N,k}, with
𝒵_{N,N} = Z_BGW² = (det[I_{i−j}(2Nt)])². A guess for general k is a matrix-argument ₁F₂ with a
k×k argument; this is untested.

**Not done.** A proof of the ₁F₂ formula (the stationary density P itself is not identified);
k ≥ 2; and hence the exact finite-N γ_N = Γ_N − Γ_{N−1}, which would give the critical
crossover at ξ₀ = D/2.

**Scope.** The block closure needs Ξ = ξ₀ × unitary. For anisotropic Ξ the only tools are the
large-N flows: (5.5) of the main note for the top, and the conjecture of §4 for the bottom.

## 9. The stationary law of the block, and all exponents at finite N (Ξ = ξ₀I)

**k = 1 density (verified).** With t = ξ₀/D, the stationary density of x = ⟨f₁,Uf₁⟩ with
respect to the Haar weight (1 − |x|²)^{N−2} d²x is

  P(x) ∝ Σ_{a,b} (2N−1)_{a+b} / ((N)_a (N)_b a! b!) · (Ntx)^a (Ntx̄)^b
     = (1/Γ(2N−1)) ∫₀^∞ dτ τ^{2N−2} e^{−τ} |₀F₁(; N; Ntτx)|².

Found by reading off the perturbative density order by order (`k1_density.py`). It solves the
stationary equation of §8 identically, checked symbolically in N through order t⁹
(`verify_density.py`). Its normalisation is exactly 𝒵_{N,1} = ₁F₂(N − ½; N, N; 4N²t²), so the
γ₁ formula of §8 follows.

This is Grabsch's (19) in compact form: an integral over an auxiliary positive variable with
weight (det H)^{2(N−k)}, here τ^{2N−2}.

**General k (conjecture).** For the k×k block X₁, with respect to Haar measure on the Stiefel
manifold,

  **P_k(X₁) ∝ ∫_{H>0} dH (det H)^{2(N−k)} e^{−Tr H} |₀F₁⁽²⁾(; N; Nt·HX₁)|²,**

where H runs over positive Hermitian k×k matrices and ₀F₁⁽²⁾(; N; M) = Σ_κ s_κ(M)/([N]_κ h_κ)
is the β = 2 matrix-argument function (s_κ Schur, h_κ hook product, [N]_κ generalised
Pochhammer). Its normalisation, by Schur orthogonality on U(N), is

  **𝒵_{N,k}(t) = Σ_{ℓ(κ)≤k} (Nt)^{2|κ|} ⟨s_κ(H²)⟩ / ([N]_κ³ h_κ),**

with ⟨·⟩ the average over the Laguerre weight (det H)^{2(N−k)} e^{−Tr H}, for which
⟨s_μ(H)⟩ = s_μ(1_k)[2N − k]_μ. Then

  **Γ_k = σ_H² k(1 − k/2N) + (D/4N) t∂_t ln 𝒵_{N,k}, γ_k = Γ_k − Γ_{k−1}.**

**Evidence for k = 2.** The k = 2 block closes on five invariants (Tr X, Tr X†, Tr X², Tr X†²,
Tr XX†) with polynomial coefficients (`k2_generator.py`). The exact series of ⟨Tr X₁⟩
(`k2_series.py`) reproduces the BGW value 2t − (8/3)t⁵ at N = 2, which validates the generator.
Against it, the formula for 𝒵_{N,2}:

| check | result |
|---|---|
| orders t², t⁴, t⁶ as rational functions of N (fitted from N = 3…16) | equal |
| N = 3, 4, 5 through t⁸ | equal |
| k = N = 2: 𝒵_{2,2} = Z_BGW² through t⁸ | equal |

A matrix-argument ₁F₂ with scalar parameters does **not** fit k = 2; the Laguerre average of
s_κ(H²) is needed.

**What this gives.** For Ξ = ξ₀I every exponent at every N, in particular

  γ_N = σ_H²/(2N) + (D/4N) t∂_t ln(Z_BGW² / 𝒵_{N,N−1}),

the analogue of Grabsch's (3). The large-N limit should reproduce √(ξ₀(ξ₀ − D/2)) without the
self-averaging assumption of §7, and the double-scaling limit at ξ₀ = D/2 gives the crossover.
Neither has been done.

**Status.** k = 1: density verified to order t⁹, not proved to all orders (a two-term
recurrence check would do it). k ≥ 2: conjecture, supported as in the table; the density
itself is not checked against the k = 2 stationary equation, only its normalisation against the
series. A determinantal form of 𝒵_{N,k} is not worked out.

## 10. General Ξ: the bottom formula (conjecture) and a bottom-edge transition

Notation: ν₊ is the law of the singular values ξ ≥ 0 of Ξ, ν its symmetrisation (the spectral
law of S), w_N the bottom flag vector in ℂ^{2N}, and M_N(ds) = ⟨w_N, E_S(ds) w_N⟩ its spectral
measure on S. The top vector has M₁(ds) = (D/2)ν(ds)/(a_* − s) (main note).

**Conjecture.** Let g ∈ [0, ξ_min) solve

  **∫ dν₊(ξ) ξ/(ξ² − g²) = 2/D.**

* If ∫dν₊/ξ > 2/D there is no root: γ_N → 0 (gapless). This is the Brezin–Gross criterion of §4.
* Otherwise γ_N → g, and **M_N(ds) = (D/2) ν(ds) / (|s| − g·sgn s)**. The normalisation of M_N is
  the equation for g, and ∫s M_N = g holds identically, so the form is self-consistent.
* If the left side is still below 2/D as g → ξ_min, then γ_N → ξ_min, with a condensate on
  the weakest channel. For one weak channel ξ_o below a bulk with root g_*:

   **γ_N → min(g_*, ξ_o),  overlap → 1 − (D/2)∫dν₊ ξ/(ξ² − ξ_o²) for ξ_o < g_*.**

This is the mirror image of the top result γ₁ − (σ_H² − D/2) = max(a_*, ξ₁): the same
house-of-cards form, with a_* − s replaced by sgn(s)(s − g). For Ξ = ξ₀I it reduces to the
derived result of §7, g² = ξ₀² − Dξ₀/2.

**Numerical tests** (D = 1, σ_A = 0). The predictions were fixed before the runs.

Two-level Ξ = diag(ξ_a on N/2 channels, ξ_b on N/2), `two_level.py`; ± ≈ 0.004:

| (ξ_a, ξ_b) | ∫dν₊/ξ | predicted γ_N | measured, N = 32 / 64 |
|---|---|---|---|
| (1, 3) | 0.67 | 0.8515 | 0.865, 0.863 |
| (0.75, 1.5) | 1.00 | 0.5740 | 0.588, 0.579 |
| (0.4, 3) | 1.42 | 0.2255 | 0.230, 0.229 |
| (0.2, 3) | 2.67 | 0 | 0.027, 0.006 (N·γ_N = 0.9, 0.4) |

The (0.4, 3) case is gapped although its weak channels alone (ξ = 0.4 < D/2) would be gapless.
The measured values sit 0.004–0.012 above the prediction. That is the size of the finite-N
terms (σ_H²/(2N) and the O(1/N) noise normalisation of these runs); for (1, 3) it does not
shrink between N = 32 and 64 within errors.

Weights of w_N on the four eigenspaces s = +ξ_a, −ξ_a, +ξ_b, −ξ_b (`bottom_weights.py`):

| case | measured | predicted |
|---|---|---|
| (1, 3), N = 64 | 0.839, 0.069, 0.059, 0.033 | 0.839, 0.069, 0.059, 0.033 |
| (0.4, 3), N = 32 | 0.703, 0.211, 0.046, 0.040 | 0.705, 0.209, 0.046, 0.040 |
| (0.75, 1.5), N = 32 | 0.700, 0.096, 0.144, 0.061 | 0.702, 0.098, 0.138, 0.062 |

The same runs reproduce the top-vector weights (D/2)ν/(a_* − s) to 0.001.

One weak channel ξ_o in a bulk ξ = 2 (g_* = 1.732), `bottom_outlier.py`, N = 64:

| ξ_o | γ_N (pred) | γ_{N−1} (pred 1.732) | overlap (pred) |
|---|---|---|---|
| 0.5 | 0.508 (0.500) | 1.743 | 0.729 (0.733) |
| 1.0 | 1.005 (1.000) | 1.750 | 0.666 (0.667) |
| 1.4 | 1.399 (1.400) | 1.746 | 0.521 (0.510) |
| 1.9 | 1.730 (1.732) | 1.755 | 0.023 (0) |

**Continuous bulk laws** (`bottom_bulk.py`, `bottom_bulk_analyse.py`; N = 64, T = 600, D = 1).
ξ_i are the quantiles of the law; g is the root of the discrete-N equation.

| law of ξ | ∫dν₊/ξ | g | measured γ_N | bulk weights, measured / predicted |
|---|---|---|---|---|
| uniform [0.35, 0.8] | 1.84 | 0.1415 | 0.139 | 0.99 – 1.02 |
| semicircle [0.4, 0.9] | 1.60 | 0.2575 | 0.257 | 0.99 – 1.02 |
| uniform [0.45, 1.2] | 1.31 | 0.3711 | 0.380 | 1.00 – 1.01 |
| uniform [0.3, 2] | 1.12 | 0.2953 | 0.305 | 0.99 – 1.10 |
| semicircle [0.6, 1.6] | 0.96 | 0.5974 | 0.606 | 0.99 – 1.02 |
| uniform [1, 3] | 0.55 | 1.0053 | 1.024 | 1.01 – 1.05 |
| semicircle [2, 4] | 0.34 | 2.0481 | 2.061 | 1.01 – 1.07 |
| uniform [0.3, 0.6] | 2.31 | none (gapless) | 0.023 (N·γ_N = 1.5) | see below |

"Bulk weights" is the ratio of the measured channel weight N(p_i⁺ + p_i⁻) to (D/2)ξ_i/(ξ_i² − g²),
in six groups of channels, leaving out the two weakest. In the first three rows g is well inside
the gap and w_N is spread over all channels. In the last four gapped rows g is within 0.01–0.02
of ξ_min and the weakest channel carries 0.2–0.5 of the weight; that weight is sensitive to
1/N shifts of g, which is where the larger deviations sit.

**Equipartition.** The weights (D/4N)/(ξ_i ∓ g) are equivalent to two statements:

* every channel has the same local Rayleigh quotient, ⟨w_N, Π_i S w_N⟩ = g ⟨w_N, Π_i w_N⟩ for all i
  (Π_i projects on the two modes ±ξ_i of channel i);
* the channel weight is m_i = ⟨w_N, Π_i w_N⟩ = (D/N) ξ_i/(ξ_i² − g²).

Measured local quotients in four groups of channels: 0.255, 0.248, 0.254, 0.258 for
semicircle [0.4, 0.9] (g = 0.2575); 0.370, 0.373, 0.378, 0.385 for uniform [0.45, 1.2]
(g = 0.371). The top vector has no such property (its local quotient is ξ_i²/a_*).

In the N-channel language (y the bottom direction of A, M = ΞU its generator, a_i = |y_i|²)
the first statement reads Re ȳ_i (My)_i = g a_i, and with the stationarity of a_i the missing
identity becomes a flux balance:

  Re⟨y, [Π_i, M] y⟩ = (D/2)(a_i − 1/N).

The right side is half the rate at which the noise relaxes a_i to 1/N. Not derived, and this
N-channel rewriting has not itself been checked numerically; the tested statements are the
weights and local quotients above.

**Gapless phase: the Brezin–Gross parameter.** For uniform [0.3, 0.6] the weights are symmetric,
p_i⁺ ≈ p_i⁻, and follow

  N p_i^± = (D/4)/√(ξ_i² + cD²),  (D/2)∫dν₊/√(ξ² + cD²) = 1.

The normalisation is exactly the Brezin–Gross condition (1/N)Σ 1/s_i = 2 of §2, so c is their
parameter (here cD² = 0.057). Measured against predicted, in eight groups of channels:
0.612 0.595 0.543 0.509 0.474 0.445 0.419 0.403 against 0.627 0.583 0.543 0.507 0.475 0.447
0.421 0.398; the unregularised (D/4)/ξ would give 0.785 … 0.430. One run only.

So in both phases the weights are (D/2)ν(s)/r(s) with a "rate" r(s): r = |s| − g·sgn s when
c = 0, and r = √(s² + cD²) when g = 0. The bottom vector looks like the soft mode of the
Brezin–Gross saddle: massless with profile 1/s_i in the strong phase, and with gap g in the
weak phase. This is consistent with §6, where 2γ_N is the slowest relaxation rate of U. It
suggests deriving §10 from the stability operator of the large-N BGW solution rather than from
the vector flow.

**What is derived and what is not.** Write J = 2P_L − 1 (reflection across the Lagrangian plane;
Jw_N = w_N, ΣJΣ = −J). Then, in Stratonovich form,

  dw_N = −J(S dt + dℋ)w_N + (g dt + ⟨w_N, dℋ w_N⟩)w_N + d𝒜 w_N,
  dJ = (S dt + dℋ) − J(S dt + dℋ)J + [d𝒜, J].

At large N the noise gives the same mutation term as at the top, and for any test function f

  d/dt ⟨w_N, f(S) w_N⟩ = −2 Re⟨w_N, f(S) J S w_N⟩ + (2g − D)⟨w_N, f(S) w_N⟩ + D∫f dν.

This holds up to the usual self-averaging. The one term that does not close is
⟨w_N, f(S) J S w_N⟩. The conjecture is equivalent to the stationary identity

  Re⟨w_N, f(S) (J − sgn S)(S − g) w_N⟩ = −(D/2)⟨w_N, f(S) w_N⟩ for all f,

i.e. J may be replaced by sgn(S) at the cost of a shift D/2. **This is not derived.** It is
not the naive statement "the plane is frozen at U = 1": the diagonal of J in the eigenbasis of S
is sgn(s)·Re U_ii ≠ sgn(s), and the off-diagonal part contributes at the same order. For
Ξ = ξ₀I the identity follows from §7.

Two leads for a derivation:

* w_N ∝ P_L u, where u obeys the linear equation du = −(S dt + dX†)u.
* The flag-resolved matrix measure W†E_S(ds)W in the QR gauge, where
  dw_j = S w_j − 2Σ_{i<j} w_i H_{ij} − w_j H_jj with H = W†SW. A kinetic closure of its
  off-diagonal elements would also give the bulk of the Lyapunov spectrum.

## 11. Next steps

1. Run N = 128 for ξ₀ = 0.4, 0.5, 0.6 to pin down κ and how it diverges at the transition.
2. Derive the closure identity of §10 (general Ξ).
3. Other classes. In AI, U = Uᵀ (COE-type BGW). In AII, U is self-dual. The Lagrangian
   reduction should hold, with β-dependent Gibbs weights.
4. A finite-N formula for ⟨Re Tr ΞU⟩ (Leutwyler–Smilga determinant) would make Γ_N exact at
   every N.

## 12. Related work

From a literature search on 2026-12-18. The references were opened by a search agent; I have
not re-read them myself, so check details before citing.

**Closest.**

* A. Grabsch, *Exact Lyapunov spectrum and localization length of the multichannel disordered
  Schrödinger equation*, arXiv:2611.34455 (Nov 2026). Class A, H = −d²/dx² + W(x) with matrix
  white noise. Uses a QR-modified Riccati matrix with γ_k = ⟨Y_kk⟩ (the analogue of the flag
  formula in §6) and gets every exponent exactly. At large N the smallest exponent is
  √(d² − J²/(4d)) below a critical energy and 0 above, vanishing with exponent 1/4 and an
  N^{−1/5} Painlevé-I crossover. Hermitian Riccati matrix; no Dirac mass, no unitary
  reflection matrix, no Gross–Witten law. **This is the main overlap and the main
  methodological lead** (finite-N formulas for all γ_k as log-ratios of partition functions).
* Y. Fyodorov, P. Le Doussal, arXiv:2610.27154; Y. Fyodorov, arXiv:2611.21067; Fyodorov,
  Le Doussal, Ossipov, J. Math. Phys. 67, 103301 (2026). Same Schrödinger model: stationary
  Riccati law, density of states, sum of exponents. No individual exponents.
* T. Misirpashaev, J. Paasschens, C. Beenakker, Physica A 236, 189 (1997). Multimode guide with
  absorption: ℓ/ξ = √(|γ|(2+|γ|)) + O(1/N), plus an exact sum rule. The same square-root
  structure, with absorption in place of the Bragg coupling.
* C. Beenakker, J. Paasschens, P. Brouwer, PRL 76, 1368 (1996). Reflection eigenvalues of an
  absorbing guide follow a Laguerre ensemble: the non-compact twin of the BGW law of §1.

**Chiral and BdG wires with a mean mass.** Brouwer, Mudry, Simons, Altland, PRL 81, 862 (1998);
Grabsch, Texier, EPL 116, 17004 (2016); and later topological-wire papers. There a mass shifts
the equally spaced ladder rigidly, γ_n ∝ μ − (β/2)(N − 2n + 1), and exponents cross zero one at
a time. Class A is different because of the mirror images.

**Not found.** A class-A DMPK equation with uniform coherent backscattering; any appearance of
the Gross–Witten–Wadia or Brezin–Gross–Witten model as a reflection-matrix law or in a
Lyapunov spectrum; an explicit statement that the flow on the Lagrangian Grassmannian has
exponents −(γ_i + γ_j) (it should follow from M. Liao, Trans. AMS 341, 253 (1994), and
San Martin–Seco, arXiv:0709.3278).

**Assessment.** The BGW reflection law, the Γ_N sum rule in this form, and the formula
γ_N → √(ξ₀(ξ₀ − D/2)) appear to be new. The phenomenon (a large-N square-root gap in the
smallest exponent) is not: Grabsch's paper has it for the Schrödinger case.
