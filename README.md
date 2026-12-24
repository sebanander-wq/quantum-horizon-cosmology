# Quantum Horizon Cosmology

[![DOI](https://zenodo.org)](https://doi.org)

Low-energy effective models of cosmological expansion, structure growth, galaxy dynamics, and laboratory quantum superposition derived from generalized horizon entropy (\(S_{\text{gen}} = S_H + S_{\text{bulk}}\)) and the continuity equation (\(\nabla_\mu T^{\mu\nu} = 0\)).

## Scope & Validity Range
- **Valid regime:** Low-energy cosmological background, linear perturbations, galactic disks, and cryogenic laboratory interferometry (\(0 \le z \lesssim 1100\), energy density \(\rho \ll \rho_{\text{Planck}}\)).
- **Out of scope:** Planck era, black hole interiors, strong local gravitational fields.
- **Null baseline:** Standard \(\Lambda\text{CDM}\) (\(w = -1\), GR) anchored by Planck CMB (\(\Omega_m = 0.315 \pm 0.007\)), Newtonian gravity on galactic scales, and unit visibility (\(V = 1.0000\)) in BMV tests.

## 5-Point Falsification Filter
Every candidate equation in this repository must pass all five criteria before being treated as viable:
1. **Zero extra free parameters:** All coefficients must emerge from horizon geometry, symmetry, or fundamental constants (\(G, \hbar, c, k_B\)).
2. **Timestamped pre-registration:** Locked equation hash (SHA-256) and Zenodo DOI prior to testing on new data releases.
3. **Blind cross-dataset validation:** Parameters locked on a training subset and tested unchanged across independent probes (SN Ia, BAO, CMB, structure growth, weak lensing, cosmic chronometers, galaxy rotation curves, and BMV interferometry).
4. **Statistical threshold:** Target \(\Delta\text{BIC} < -10\) against \(\Lambda\text{CDM}\) and progression toward \(5\sigma\) across independent instruments.
5. **Physical & correspondence limits:** Generalized second law (\(dS_{\text{tot}} \ge 0\)), gravitational wave speed (\(c_T = c\)), ghost-free stability (`EFTofDE`), Solar System & laboratory screening, and exact recovery of \(E(0) = 1\) and \(\Lambda\text{CDM}\) when corrections vanish.

## Tested Hypotheses Log (Stage I — Phases 1 to 4)

| Version | Equation / Ansatz | Extra Params | SHA-256 (short) | Benchmark & Cross-Test Result | Status |
| :--- | :--- | :---: | :--- | :--- | :--- |
| **`v1a`** | \(\eta_0 = 1 - \Omega_m\) (pure \(\sqrt{E}\), no \(\Lambda\)) | 0 | `6dac3774327256bd` | DESI DR1 + CMB: \(\chi^2 = 10.21\) vs. \(6.02\), \(\Delta\text{BIC} = +4.19\), \(w(0) = -0.760\) | **EXCLUDED (`FAIL`)** |
| **`v2a`** | \(\eta_0 = -\Omega_m / 3\) (volume-area coupling) | 0 | `83e5adc4582dbd1e` | DESI DR1 + CMB: \(\chi^2 = 5.69\) vs. \(6.02\), \(\Delta\text{BIC} = -0.33\), \(w(0) = -1.023 < -1\) | **EXCLUDED (phantom ghost risk)** |
| **`v3a`** | \(E(z) = \Omega_m(1+z)^3 + (1-\Omega_m)\left[1 + \frac{\Omega_m}{3}\ln(1+z)\right]\)<br>\(a_0(z) = \frac{c H(z)}{2\pi}\) | 0 | `6136f66d8a3fabe4`<br>`9356bcc9db236907`<br>`cfe0e58585278239` | **1. Background:** Full cov Pantheon+ (`STAT+SYS`) \(\to\) DESI DR2 + CMB: \(\Omega_m = 0.3176\), \(\chi^2 = 14.38\) vs. \(28.43\), \(\Delta\text{BIC} = -14.05\), \(w(0) = -0.965\), \(dS_H/dt \ge 0\)<br>**2. Perturbations & Lensing:** \(c_T = c\), \(\min(1+w)=0.0204 > 0\), Cassini PPN `PASS`; RSD + DESI DR2 **\(\Delta\text{BIC} = -14.78\)**; 4 weak lensing probes (\(S_8 = 0.8345\)) **\(\Delta\text{BIC} = -17.64\)**; 32 cosmic chronometers \(\chi^2 = 14.58\)<br>**3. Galaxies (SPARC, 2,693 pts):** \(a_0(0) = 1.042 \times 10^{-10}\,\text{m/s}^2 \to \text{RMS} = 0.134\,\text{dex}\) (vs. Newton \(0.514\,\text{dex}\), core bias \(+0.001\,\text{dex}\))<br>**4. Lab Superposition (BMV):** Screening suppresses decoherence (\(\Gamma_{\text{grav}} \sim 10^{-8}\,\text{s}^{-1}\)), predicting \(V_{\text{v3a}} = 1.0000\) | **PRE-REGISTERED CANDIDATE (see `ZENODO_PREDICTIONS_v3a.md` & `ZENODO_PREDICTIONS_v3a_BMV.md`)** |
| **`v4a`** | Saturated backup: \(\ln(1+z) \to \frac{z}{1+z}\) | 0 | — | Held in reserve for full Boltzmann CMB MCMC on Devana (\(100\,\theta_* = 1.04110\), joint \(\Delta\text{BIC} = -2.60\) vs. `v3a` \(-2.77\)) | **RESERVED BACKUP** |

## Pre-Registered Predictions
Exact falsifiable numerical predictions for upcoming surveys (**Euclid DR1**, **DESI DR3**, **Vera C. Rubin LSST**, **Nancy Grace Roman**) and laboratory **BMV** interferometry are locked with SHA-256 verification in:
- [`ZENODO_PREDICTIONS_v3a.md`](ZENODO_PREDICTIONS_v3a.md)
- [`ZENODO_PREDICTIONS_v3a_BMV.md`](ZENODO_PREDICTIONS_v3a_BMV.md)

## Repository Structure
- `milestone1_v1.py`: Initial symbolic gate and synthetic diagnostic benchmark (`v1a`, `v1b`).
- `milestone1_v1_desi.py`: Real DESI DR1 BAO + Planck CMB test excluding `v1a`.
- `milestone1_v2_desi.py`: Volume-area coupling test (`v2a`) excluded under strict ghost-free bound (\(w \ge -1\)).
- `milestone1_v3_pantheon.py`: Cross-instrument test on Pantheon+ (1,590 SN Ia) \(\to\) DESI DR1 BAO.
- `milestone1_v3_full_cov.py`: Full covariance test (`STAT+SYS` \(1590\times 1590\) + DESI DR2 \(13\times 13\) covariance).
- `milestone1_v3_growth_eft.py`: Linear growth ODE (\(f\sigma_8(z)\), \(S_8\)), `EFTofDE` ghost-free stability, and Solar System Cassini PPN check.
- `milestone1_v3_sparc_galaxies.py`: Radial Acceleration Relation test on 2,693 SPARC rotation curve points with \(a_0(0) = cH_0/(2\pi)\).
- `milestone1_v3_zenodo_predictions.py` & `ZENODO_PREDICTIONS_v3a.md`: Timestamped falsification table for future cosmological releases.
- `milestone2_v3_bmv_test.py` & `ZENODO_PREDICTIONS_v3a_BMV.md`: Laboratory BMV quantum superposition decoherence bound and visibility predictions (\(V_{\text{v3a}} = 1.0000\)).
- `milestone1_v3_cmb_acoustic_test.py`: Pre-Devana acoustic angle (\(100\,\theta_*\)) diagnostic comparing `v3a` and saturated backup `v4a` against Planck 2018.
- `milestone1_v3_devana_forecast.py`: Joint `Pantheon+ + DESI DR2 + CMB` pre-test with free \(H_0\) and mock \(5\sigma\) forecast for Euclid DR1, DESI DR3, and Vera C. Rubin LSST.
- `milestone1_v3_chronometers_lensing.py`: Independent consistency check on 32 cosmic chronometers \(H(z)\) and weak lensing surveys (DES Y3, KiDS-1000, KiDS-Legacy, HSC Y3).

## Requirements
```text
numpy
scipy
sympy
```
