# Co-Arising Gravitational Vacuum (Paper I — Astrophysics & Cosmology)

**Paper:** [*Potential-Depth Decoherence and the Co-Arising Scaling Law in Relativistic Modified Gravity: Full-Covariance Bayesian Evidence, Blind REXCESS Cluster Validation, and Linear Cosmology Constraints*](paper/Paper1_CoArising_Gravitational_Vacuum.md)

Pure Python 3 standard-library reproducibility archive (zero external pip dependencies required) containing all equations, strong-field unit tests, public datasets, Bayesian covariance audits, 1D SSFM merger solvers, and a ready-to-run `CLASS_AeST` configuration.

## Headline Results
- **Co-Arising Scaling Law:** `R(x) = R_0 [1 + (x / x_0)^2]^s` (`x = |Phi|/c^2`, `s = +1` for `a_eff`, `s = -1` for `f_coh`), with automatic General Relativity recovery (`< 1e-15` at `1 AU`, `< 1e-25` on Neutron Stars & Black Hole horizons).
- **161-Point Strict Block Covariance (`rho = 0.70, sys = 0.05 dex`):** FLRW `2.0 R_200` turnaround gauge (`|Phi_0|/c^2 = 1.99e-5, p = 1.80`) matches X-COP `R_200` weak lensing to `1%` (`1.01x`), achieves **`ln B = +44.73`** (`red_chi2 = 0.854`) vs. 4-param Hydro-LCDM + HSE bias, and predicts a `+14%` Euclid/DESI excess at `3.0 R_500`.
- **Zero-Parameter Blind REXCESS 31 Clusters (`N-01`):** `0.0597 dex` RMS (`red_chi2 = 0.56` at canonical `p = 2, k = 1`) and `0.0823 dex` (`red_chi2 = 1.06` turnaround), crushing Standard MOND (`chi2 = 141.6`) and locked Hydro-LCDM (`632.2`) with `< 0.02 dex` CC–NCC bias.
- **Cosmology & Mergers (`V-3.1`, `N-03`, `Exp 13`):** Linear CMB/BAO/RSD perturbations tighten `xi <= 2.0 kpc` (`xi_cov/sqrt(K_2) <= 3.3 pc`), passing 4/4 dissociative mergers and 20-point `Planck theta_* + DESI DR1 2024 BAO + eBOSS RSD` (`dChi2 = +0.08` vs. LCDM).
- **Honest Caveat (`N-02`):** Across 10 Toloba+23 Virgo GC-UDGs, `NGVSUDG-11 / VLSB-B` (`11` HST-resolved GCs, `+3.9 sigma`) remains an explicit unresolved tension pending stellar-body `sigma_*` spectroscopy.

## Quick Verification
```bash
# Run all gravitational & strong-field unit tests
./scripts/run.sh --test

# Reproduce key Paper I audits
./scripts/run.sh experiments/25_co_arising_p2_canonical_audit.py
./scripts/run.sh experiments/07_v12_covariance_bayesian_lcdm.py
./scripts/run.sh experiments/18_n03_joint_planck_desi_rsd.py
./scripts/run.sh experiments/13_v23_merger_ensemble_ssfm.py
```
