# DMPK extension of the Lyapunov phase transition

Working notes and checks for the flux-preserving (DMPK) version of the
Lyapunov transition in *Random matrix products with phase transitions in the
Lyapunov exponent spectrum* (Feng and Chalker). Kept separately from the paper
repository, which ignores `notes/`.

## Contents

- `dmpk_lyapunov_phase_transition.md`: the note. Model, main result
  (leading exponents and overlaps for backward and forward scattering strengths
  sigma_H^2, sigma_A^2), and the large-N proof organised in six steps.
- `simulations/check_sigmaA.py`: k = 1 check of the large-N predictions,
  using the projective dynamics with exact O(N) sampling of the noise.
- `simulations/results_k1.txt`: output of that check.

## Running the simulations

Needs numpy and scipy, e.g. the `kwant-env` micromamba environment:

    ~/micromamba/envs/kwant-env/bin/python simulations/check_sigmaA.py 300 1

The second argument selects one of six cases (see the script's docstring).
