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
| Deep in the gapped phase: γ_N ≈ ⟨Re Tr ΞU⟩/N − D²/(32ξ₀) (Ξ = ξ₀I). | asymptotic; numerically good |
| A closed formula for γ_N, or for κ, in general. | open |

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

## 6. Next steps

1. Run N = 128 for ξ₀ = 0.4, 0.5, 0.6 to pin down κ and how it diverges at the transition.
2. Test the gap criterion with a non-uniform Ξ whose singular values are bounded away from 0
   but cross ∫dν/|ξ| = 2/D, e.g. a two-level Ξ.
3. Other classes. In AI, U = Uᵀ (COE-type BGW). In AII, U is self-dual. The Lagrangian
   reduction should hold, with β-dependent Gibbs weights.
4. A finite-N formula for ⟨Re Tr ΞU⟩ (Leutwyler–Smilga determinant) would make Γ_N exact at
   every N.
