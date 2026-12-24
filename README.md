# Quantum Horizon Cosmology
https://doi.org/10.5281/zenodo.25597636

Low-energy effective models of cosmological expansion, structure growth, and galaxy dynamics derived from generalized horizon entropy (\(S_{\text{gen}} = S_H + S_{\text{bulk}}\)) and the continuity equation (\(\nabla_\mu T^{\mu\nu} = 0\)).

## Scope & Validity Range
- **Valid regime:** Low-energy cosmological background, linear perturbations, and galactic disks (\(0 \le z \lesssim 1000\), energy density \(\rho \ll \rho_{\text{Planck}}\)).
- **Out of scope:** Planck era, black hole interiors, strong local gravitational fields.
- **Null baseline:** Standard ΛCDM (w = -1, GR) anchored by Planck CMB matter density (\(\Omega_m = 0.315 \pm 0.007\)) and Newtonian gravity on galactic scales.

## 5-Point Falsification Filter
Every candidate equation in this repository must pass all five criteria before being treated as viable:
1. **Zero extra free parameters:** All coefficients must emerge from horizon geometry, symmetry, or fundamental constants (\(G, \hbar, c, k_B\)).
2. **Timestamped pre-registration:** Locked equation hash (SHA-256) and Zenodo DOI prior to testing on new data releases.
3. **Blind cross-dataset validation:** Parameters locked on a training subset and tested unchanged across independent probes (SN Ia, BAO, CMB, structure growth, galaxy rotation curves).
4. **Statistical threshold:** Target ΔBIC < -10 against ΛCDM and progression toward 5σ across independent instruments.
5. **Physical & correspondence limits:** Generalized second law (\(dS_{\text{tot}} \ge 0\)), gravitational wave speed (\(c_T = c\)), ghost-free stability (`EFTofDE`), Solar System screening, and exact recovery of E(0) = 1, early-universe matter scaling (\(z \gg 1\)), and ΛCDM when corrections vanish.

## Tested Hypotheses Log (Milestone 1 — Phases 1 to 3)

| Version | Equation / Ansatz | Extra Params | SHA-256 (short) | Benchmark & Blind Cross-Test Result | Status |
| :--- | :--- | :---: | :---: | :--- | :--- |
| **`v1a`** | \(\eta_0 = 1 - \Omega_m\) (pure \(\sqrt{E}\), no Λ) | 0 | `6dac3774327256bd` | DESI DR1 + CMB: χ² = 10.21 vs. 6.02, ΔBIC = +4.19, w(0) = -0.760 | **EXCLUDED (`FAIL`)** |
| **`v2a`** | \(\eta_0 = -\Omega_m / 3\) (volume-area coupling) | 0 | `83e5adc4582dbd1e` | DESI DR1 + CMB: χ² = 5.69 vs. 6.02, ΔBIC = -0.33, w(0) = -1.023 < -1 | **EXCLUDED (phantom ghost risk)** |
| **`v3a`** | \(E(z) = \Omega_m(1+z)^3 + (1-\Omega_m)[1 + \frac{\Omega_m}{3}\ln(1+z)]\)<br>\(a_0(z) = \frac{c H(z)}{2\pi}\) | 0 | `6136f66d8a3fabe4`<br>`9356bcc9db236907` | **1. Background:** Full cov Pantheon+ (`STAT+SYS`) → DESI DR2 + CMB: \(\Omega_m = 0.3176\), χ² = 14.38 vs. 28.43, ΔBIC = -14.05, w(0) = -0.965, \(dS_H/dt \ge 0\)<br>**2. Perturbations (`EFTofDE`):** \(c_T = c\), \(\min(1+w)=0.0204 > 0\), Cassini PPN `PASS`; RSD growth χ² = 7.07 vs. 7.80 (combined **ΔBIC = -14.78**), S₈ = 0.834 vs. 0.851<br>**3. Galaxies (SPARC, 2,693 pts):** a₀(0) = 1.042 × 10⁻¹⁰ m/s² → RMS = 0.134 dex (vs. Newton 0.514 dex, core bias +0.001 dex) | **PRE-REGISTERED CANDIDATE (see `ZENODO_PREDICTIONS_v3a.md`)** |

## Pre-Registered Predictions
Exact falsifiable numerical predictions for upcoming surveys (**Euclid DR1**, **DESI DR3**, **Vera C. Rubin LSST**, **Nancy Grace Roman**) are locked with SHA-256 verification in [`ZENODO_PREDICTIONS_v3a.md`](ZENODO_PREDICTIONS_v3a.md).

## Repository Structure
- `milestone1_v1.py`: Initial symbolic gate and synthetic diagnostic benchmark (`v1a`, `v1b`).
- `milestone1_v1_desi.py`: Real DESI DR1 BAO + Planck CMB test excluding `v1a`.
- `milestone1_v2_desi.py`: Volume-area coupling test (`v2a`) excluded under strict ghost-free bound (w ≥ -1).
- `milestone1_v3_pantheon.py`: Cross-instrument test on Pantheon+ (1,590 SN Ia) → DESI DR1 BAO.
- `milestone1_v3_full_cov.py`: Full covariance test (`STAT+SYS` 1590× 1590 + DESI DR2 13× 13 covariance).
- `milestone1_v3_growth_eft.py`: Linear growth ODE (fσ₈(z), S₈), `EFTofDE` ghost-free stability, and Solar System Cassini PPN check.
- `milestone1_v3_sparc_galaxies.py`: Radial Acceleration Relation test on 2,693 SPARC rotation curve points with a₀(0) = cH₀/(2π).
- `milestone1_v3_zenodo_predictions.py` & `ZENODO_PREDICTIONS_v3a.md`: Timestamped falsification table for future data releases.

## Requirements
```text
numpy
scipy
sympy
```
