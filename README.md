# DMPK extension of the Lyapunov phase transition

Working notes and checks for the flux-preserving (DMPK) version of the
Lyapunov transition in *Random matrix products with phase transitions in the
Lyapunov exponent spectrum* (Feng and Chalker). Kept separately from the paper
repository, which ignores `notes/`.

## Contents

- `dmpk_lyapunov_phase_transition.md`: the note. Model, main result
  (leading exponents and overlaps for backward and forward scattering strengths
  sigma_H^2, sigma_A^2), and the large-N proof organised in six steps.
- `closure_lemma.md`: the abstract version. A closure lemma for isotropic
  Brownian motion on G/K with a drift in p, the variational (free-fitness,
  Fisher–Rao gradient) structure behind the proof, and what remains open per
  symmetry class.
- `cartan_classes_setup.md`: the SDE setup used for all ten symmetry classes
  (group forms, involutions, noise construction, normalisation, algorithm).
- `bottom_exponent.md`: the smallest positive exponent gamma_N (transport).
  Sections 1-4: exact reduction to the reflection matrix, the stationary law
  of the k-block for Xi = xi0*I, all exponents at finite N, and
  gamma_N = sqrt(xi0(xi0-D/2)) at large N. Sections 5-6: general Xi.
  Appendix A: proof of the block law. Appendix B: all numerical checks.
  Appendix C: an independent large-N closure.
- `simulations/k1_*.py`, `k2_*.py`, `verify_density.py`: exact perturbation
  series for the k = 1 and k = 2 blocks and checks of the stationary density.
- `simulations/proof_appendix.py`: numerical checks of every formula in the
  proof of the block stationary law (`bottom_exponent.md` Appendix A).
- `simulations/proof_check.py`, `proof_lemma.py`, `proof_int.py`,
  `proof_L0_symmetry.py`: checks of the earlier symmetric-gauge version of
  that proof.
- `simulations/gamma_N_saddle.py`: large-N gamma_N from the saddle point of
  the exact partition functions (section 10). Usage:
  `gamma_N_saddle.py [matrix size] [t1,t2,...]`.
- `simulations/two_level.py`, `bottom_weights.py`, `bottom_outlier.py`,
  `bottom_bulk.py`, `bottom_bulk_analyse.py`: tests of the general-Xi
  formula (section 5).
- `simulations/bottom_green.py`, `kappa_gapless.py`, `top_second_moment.py`: tests of the
  Green's-function derivation (`bottom_exponent.md` §6, Appendix B.8, B.9, D.5): the row vector of
  the two-sided Green's function, the 1/N coefficient in the strong phase, and the exact
  second-moment exponent at the top.
- `simulations/spectrum_closed_form.py`, `spectrum_saddle.py`, `crossover.py`: the whole
  Lyapunov spectrum for Xi = xi0 I in closed form and from the numerical saddle
  (`bottom_exponent.md` §4.1, Appendix D.6), the crossover at xi0 = D/2 (§4.2, B.10) and the
  energy dependence (§6.6, B.11). `crossover.py OUT.npy NPROC N:xi0:E:T,...` normalises the
  noise exactly; xi0 may be `x=<value>`, meaning xi0 = 1/2 + x N^(-2/3).
- `simulations/exact_identities.py`, `phi_variance.py`: checks for `bottom_exponent.md` Appendix E:
  the exact decomposition of the bottom growth and the time-reversal identity (small N), and
  the fluctuations of the local mass <w_N, S w_N> versus N.
- `simulations/draw_diagrams.py`: draws the Feynman diagrams of `bottom_exponent.md`
  Appendix D.8 into `figures/`.
- `simulations/check_varprinciple.py`: checks that argmax of the free fitness
  reproduces the condensate weight and that sup F = (D/2) J_GH.
- `simulations/cartan_classes.py`: the transition across ten symmetry classes
  (generic K-invariant noise by projection onto the Lie algebra). Results in
  `simulations/results_cartan.json` and `.log`; summary in `closure_lemma.md` §9.
- `simulations/bottom_exponent.py`: full positive spectrum (k = N) in class A,
  for gamma_N. Results in `simulations/results_bottom.json`.
  Usage: `bottom_exponent.py OUT.json [full:0.25,half:2,...]`; set
  `OMP_NUM_THREADS=1`, since the Pool workers oversubscribe BLAS otherwise.
- `simulations/bgw_gibbs_mc.py`: Metropolis check of the BGW Gibbs law against
  Brezin–Gross.
- `simulations/check_sigmaA.py`: k = 1 check of the large-N predictions,
  using the projective dynamics with exact O(N) sampling of the noise.
- `simulations/results_k1.txt`: output of that check.

## Running the simulations

Needs numpy and scipy, e.g. the `kwant-env` micromamba environment:

    ~/micromamba/envs/kwant-env/bin/python simulations/check_sigmaA.py 300 1

The second argument selects one of six cases (see the script's docstring).
