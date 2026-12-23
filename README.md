# Quantum Horizon Cosmology

Low-energy effective models of cosmological expansion and dark energy derived from generalized horizon entropy (\(S_{\text{gen}} = S_H + S_{\text{bulk}}\)) and the continuity equation (\(\nabla_\mu T^{\mu\nu} = 0\)).

## Scope & Validity Range
- **Valid regime:** Low-energy cosmological background and linear perturbations (\(0 \le z \lesssim 1000\), energy density \(\rho \ll \rho_{\text{Planck}}\)).
- **Out of scope:** Planck era, black hole interiors, strong local gravitational fields.
- **Null baseline:** Standard \(\Lambda\text{CDM}\) (\(w = -1\)) anchored by Planck CMB matter density (\(\Omega_m = 0.315 \pm 0.007\)).

## 5-Point Falsification Filter
Every candidate equation in this repository must pass all five criteria before being treated as viable:
1. **Zero extra free parameters:** All coefficients must emerge from horizon geometry, symmetry, or fundamental constants (\(G, \hbar, c, k_B\)).
2. **Timestamped pre-registration:** Locked equation hash (SHA-256) and Zenodo DOI prior to testing on new data releases.
3. **Blind cross-dataset validation:** Parameters locked on a training subset and tested unchanged across independent probes (SN Ia, BAO, CMB, structure growth).
4. **Statistical threshold:** Target \(\Delta\text{BIC} < -10\) against \(\Lambda\text{CDM}\) and progression toward \(5\sigma\) across independent instruments.
5. **Physical & correspondence limits:** Generalized second law (\(dS_{\text{tot}} \ge 0\)), gravitational wave speed (\(c_T = c\)), ghost-free stability (`EFTofDE`), Solar System screening, and exact recovery of \(E(0) = 1\), early-universe matter scaling (\(z \gg 1\)), and \(\Lambda\text{CDM}\) when corrections vanish.

## Tested Hypotheses Log (Milestone 1)

| Version | Equation / Ansatz | Extra Params | SHA-256 (short) | Benchmark & Blind Cross-Test Result | Status |
| :--- | :--- | :---: | :---: | :--- | :--- |
| **`v1a`** | \(\eta_0 = 1 - \Omega_m\) (pure \(\sqrt{E}\), no \(\Lambda\)) | 0 | `6dac3774327256bd` | DESI DR1 + CMB: \(\chi^2 = 10.21\) vs. \(6.02\), \(\Delta\text{BIC} = +4.19\), \(w(0) = -0.760\) | **EXCLUDED (`FAIL`)** |
| **`v2a`** | \(\eta_0 = -\Omega_m / 3\) (volume-area coupling) | 0 | `83e5adc4582dbd1e` | DESI DR1 + CMB: \(\chi^2 = 5.69\) vs. \(6.02\), \(\Delta\text{BIC} = -0.33\), \(w(0) = -1.023 < -1\) | **EXCLUDED (phantom ghost risk)** |
| **`v3a`** | \(E(z) = \Omega_m(1+z)^3 + (1-\Omega_m)[1 + \frac{\Omega_m}{3}\ln(1+z)]\) | 0 | `6136f66d8a3fabe4` | Full cov Pantheon+ (`STAT+SYS`) \(\to\) DESI DR2 + CMB: \(\Omega_m = 0.3176\), \(\chi^2 = 14.38\) vs. \(28.43\), \(\Delta\text{BIC} = -14.05\), \(w(0) = -0.965\), \(dS_H/dt \ge 0\) | **CANDIDATE (passed full cov background; pending `EFTofDE` growth test)** |

## Requirements
```text
numpy
scipy
sympy
```
