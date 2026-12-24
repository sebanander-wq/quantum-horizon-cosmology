# Quantum Horizon Cosmology

[![DOI](https://zenodo.org)](https://doi.org)

Low-energy effective models of cosmological expansion, structure growth, galaxy dynamics, and laboratory quantum superposition derived from generalized horizon entropy (`S_gen = S_H + S_bulk`) and the continuity equation (`∇_μ T^{μν} = 0`).

## Scope & Validity Range
- **Valid regime:** Low-energy cosmological background, linear perturbations, galactic disks, and cryogenic laboratory interferometry (`0 ≤ z ≲ 1100`, energy density `ρ ≪ ρ_Planck`).
- **Out of scope:** Planck era, black hole interiors, strong local gravitational fields.
- **Null baseline:** Standard ΛCDM (`w = -1`, GR) anchored by Planck CMB (`Ω_m = 0.315 ± 0.007`), Newtonian gravity on galactic scales, and unit visibility (`V = 1.0000`) in BMV tests.

## 5-Point Falsification Filter
Every candidate equation in this repository must pass all five criteria before being treated as viable:
1. **Zero extra free parameters:** All coefficients must emerge from horizon geometry, symmetry, or fundamental constants (`G, ℏ, c, k_B`).
2. **Timestamped pre-registration:** Locked equation hash (SHA-256) and Zenodo DOI prior to testing on new data releases.
3. **Blind cross-dataset validation:** Parameters locked on a training subset and tested unchanged across independent probes (SN Ia, BAO, CMB, structure growth, weak lensing, cosmic chronometers, galaxy rotation curves, and BMV interferometry).
4. **Statistical threshold:** Target `ΔBIC < -10` against ΛCDM and progression toward `5σ` across independent instruments.
5. **Physical & correspondence limits:** Generalized second law (`dS_tot ≥ 0`), gravitational wave speed (`c_T = c`), ghost-free stability (`EFTofDE`), Solar System & laboratory screening, and exact recovery of `E(0) = 1` and ΛCDM when corrections vanish.

## Tested Hypotheses Log (Stage I — Phases 1 to 4)

| Version | Equation / Ansatz | Extra Params | SHA-256 (short) | Benchmark & Cross-Test Result | Status |
| :--- | :--- | :---: | :--- | :--- | :--- |
| **`v1a`** | `η_0 = 1 - Ω_m` (pure `√E`, no Λ) | 0 | `6dac3774327256bd` | DESI DR1 + CMB: `χ² = 10.21` vs. `6.02`, `ΔBIC = +4.19`, `w(0) = -0.760` | **EXCLUDED (`FAIL`)** |
| **`v2a`** | `η_0 = -Ω_m / 3` (volume-area coupling) | 0 | `83e5adc4582dbd1e` | DESI DR1 + CMB: `χ² = 5.69` vs. `6.02`, `ΔBIC = -0.33`, `w(0) = -1.023 < -1` | **EXCLUDED (phantom ghost risk)** |
| **`v3a`** | `E(z) = Ω_m(1+z)³ + (1-Ω_m)[1 + (Ω_m/3)ln(1+z)]`<br>`a_0(z) = c·H(z)/(2π)` | 0 | `6136f66d8a3fabe4`<br>`9356bcc9db236907`<br>`cfe0e58585278239` | **1. Background:** Full cov Pantheon+ (`STAT+SYS`) → DESI DR2 + CMB: `Ω_m = 0.3176`, `χ² = 14.38` vs. `28.43`, `ΔBIC = -14.05`, `w(0) = -0.965`, `dS_H/dt ≥ 0`<br>**2. Perturbations & Lensing:** `c_T = c`, `min(1+w) = 0.0204 > 0`, Cassini PPN `PASS`; RSD + DESI DR2 **`ΔBIC = -14.78`**; 4 weak lensing probes (`S_8 = 0.8345`) **`ΔBIC = -17.64`**; 32 cosmic chronometers `χ² = 14.58`<br>**3. Galaxies (SPARC, 2,693 pts):** `a_0(0) = 1.042 × 10⁻¹⁰ m/s²` → `RMS = 0.134 dex` (vs. Newton `0.514 dex`, core bias `+0.001 dex`)<br>**4. Lab Superposition (BMV):** Screening suppresses decoherence (`Γ_grav ~ 10⁻⁸ s⁻¹`), predicting `V_v3a = 1.0000` | **PRE-REGISTERED CANDIDATE (see `ZENODO_PREDICTIONS_v3a.md` & `ZENODO_PREDICTIONS_v3a_BMV.md`)** |
| **`v4a`** | Saturated backup: `ln(1+z) → z/(1+z)` | 0 | — | Held in reserve for full Boltzmann CMB MCMC on Devana (`100·θ_* = 1.04110`, joint `ΔBIC = -2.60` vs. `v3a` `-2.77`) | **RESERVED BACKUP** |

## Pre-Registered Predictions
Exact falsifiable numerical predictions for upcoming surveys (**Euclid DR1**, **DESI DR3**, **Vera C. Rubin LSST**, **Nancy Grace Roman**) and laboratory **BMV** interferometry are locked with SHA-256 verification in:
- [`ZENODO_PREDICTIONS_v3a.md`](ZENODO_PREDICTIONS_v3a.md)
- [`ZENODO_PREDICTIONS_v3a_BMV.md`](ZENODO_PREDICTIONS_v3a_BMV.md)

## Repository Structure
- `milestone1_v1.py`: Initial symbolic gate and synthetic diagnostic benchmark (`v1a`, `v1b`).
- `milestone1_v1_desi.py`: Real DESI DR1 BAO + Planck CMB test excluding `v1a`.
- `milestone1_v2_desi.py`: Volume-area coupling test (`v2a`) excluded under strict ghost-free bound (`w ≥ -1`).
- `milestone1_v3_pantheon.py`: Cross-instrument test on Pantheon+ (1,590 SN Ia) → DESI DR1 BAO.
- `milestone1_v3_full_cov.py`: Full covariance test (`STAT+SYS` 1590×1590 + DESI DR2 13×13 covariance).
- `milestone1_v3_growth_eft.py`: Linear growth ODE (`fσ_8(z)`, `S_8`), `EFTofDE` ghost-free stability, and Solar System Cassini PPN check.
- `milestone1_v3_sparc_galaxies.py`: Radial Acceleration Relation test on 2,693 SPARC rotation curve points with `a_0(0) = c·H_0/(2π)`.
- `milestone1_v3_zenodo_predictions.py` & `ZENODO_PREDICTIONS_v3a.md`: Timestamped falsification table for future cosmological releases.
- `milestone2_v3_bmv_test.py` & `ZENODO_PREDICTIONS_v3a_BMV.md`: Laboratory BMV quantum superposition decoherence bound and visibility predictions (`V_v3a = 1.0000`).
- `milestone1_v3_cmb_acoustic_test.py`: Pre-Devana acoustic angle (`100·θ_*`) diagnostic comparing `v3a` and saturated backup `v4a` against Planck 2018.
- `milestone1_v3_devana_forecast.py`: Joint `Pantheon+ + DESI DR2 + CMB` pre-test with free `H_0` and mock `5σ` forecast for Euclid DR1, DESI DR3, and Vera C. Rubin LSST.
- `milestone1_v3_chronometers_lensing.py`: Independent consistency check on 32 cosmic chronometers `H(z)` and weak lensing surveys (DES Y3, KiDS-1000, KiDS-Legacy, HSC Y3).

## Requirements
```text
numpy
scipy
sympy
```
