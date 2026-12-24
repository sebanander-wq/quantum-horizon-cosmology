import hashlib
from datetime import datetime, timezone
import numpy as np
from scipy.optimize import minimize_scalar

# ==============================================================================
# NEZAVISLY PC TEST: KOZMICKE CHRONOMETRE H(z) + SLABE SOSOVKOVANIE (DES / KiDS)
# Zamknute parametre z treningovej ery (0 novych volnych parametrov!)
# ==============================================================================
OM_V3A_LOCKED = 0.3176
OM_LCDM_LOCKED = 0.3307  # Zamknute zo supernov Pantheon+ pre ferove porovnanie
SIGMA8_PLANCK = 0.8110

# 32 publikovanych merani kozmickych chronometrov H(z) [z, H(z) km/s/Mpc, chyba]
# (Moresco et al., Simon et al., Stern et al., Ratsimbazafy et al. - bez BAO a SN!)
COSMIC_CHRONOMETERS = np.array([
    [0.070,  69.0, 19.6], [0.090,  69.0, 12.0], [0.120,  68.6, 26.2],
    [0.170,  83.0,  8.0], [0.179,  75.0,  4.0], [0.199,  75.0,  5.0],
    [0.200,  72.9, 29.6], [0.270,  77.0, 14.0], [0.280,  88.8, 36.6],
    [0.352,  83.0, 14.0], [0.3802, 83.0, 13.5], [0.400,  95.0, 17.0],
    [0.4004, 77.0, 10.2], [0.4247, 87.1, 11.2], [0.4497, 92.8, 12.9],
    [0.470,  89.0, 49.6], [0.4783, 80.9,  9.0], [0.480,  97.0, 62.0],
    [0.593, 104.0, 13.0], [0.680,  92.0,  8.0], [0.750,  98.8, 33.6],
    [0.781, 105.0, 12.0], [0.875, 125.0, 17.0], [0.880,  90.0, 40.0],
    [0.900, 117.0, 23.0], [1.037, 154.0, 20.0], [1.300, 168.0, 17.0],
    [1.363, 160.0, 33.6], [1.430, 177.0, 18.0], [1.530, 140.0, 14.0],
    [1.750, 202.0, 40.0], [1.965, 186.5, 50.4],
])

# Oficialne vysledky slabeho gravitacneho sosovkovania S8 = sigma8 * sqrt(Om / 0.3)
WEAK_LENSING_PROBES = [
    ("DES Y3 (3x2pt)",       0.776, 0.017),
    ("KiDS-1000 (Cosmic)",   0.759, 0.024),
    ("KiDS-Legacy (2025)",   0.815, 0.021),
    ("HSC Y3 (Shear)",       0.769, 0.031),
]

def E_lcdm(z, Om):
    return Om * (1.0 + z) ** 3 + (1.0 - Om)

def E_v3a(z, Om):
    return Om * (1.0 + z) ** 3 + (1.0 - Om) * (1.0 + (Om / 3.0) * np.log1p(z))

def run_independent_pc_tests():
    z_cc = COSMIC_CHRONOMETERS[:, 0]
    H_cc = COSMIC_CHRONOMETERS[:, 1]
    err_cc = COSMIC_CHRONOMETERS[:, 2]
    n_cc = len(z_cc)

    print("=" * 94)
    print("NEZAVISLE PC OVERENIE (BEZ BAO A SUPERNOV): KOZMICKE CHRONOMETRE H(z) + WEAK LENSING")
    print("Zamknute Om z Pantheon+ (0 volnych param. navyse): LCDM = 0.3307 | v3a = 0.3176")
    print("=" * 94)

    # 1. KOZMICKE CHRONOMETRE H(z) (marginalizacia cez celkovu skalu H0)
    res_l = minimize_scalar(
        lambda H0: np.sum(((H_cc - H0 * np.sqrt(E_lcdm(z_cc, OM_LCDM_LOCKED))) / err_cc) ** 2),
        bounds=(55.0, 80.0),
        method="bounded",
    )
    res_3a = minimize_scalar(
        lambda H0: np.sum(((H_cc - H0 * np.sqrt(E_v3a(z_cc, OM_V3A_LOCKED))) / err_cc) ** 2),
        bounds=(55.0, 80.0),
        method="bounded",
    )

    c2_cc_l = float(res_l.fun)
    c2_cc_3a = float(res_3a.fun)
    dbic_cc = c2_cc_3a - c2_cc_l

    print("\n1. KOZMICKE CHRONOMETRE H(z) (32 GALAXII, 0.07 <= z <= 1.97):")
    print(f"  LCDM (Om=0.3307) : H0_cc = {res_l.x:.2f} km/s/Mpc | chi2 = {c2_cc_l:.2f} (chi2/dof = {c2_cc_l/(n_cc-1):.2f}) | delta_BIC = +0.00")
    print(f"  v3a  (Om=0.3176) : H0_cc = {res_3a.x:.2f} km/s/Mpc | chi2 = {c2_cc_3a:.2f} (chi2/dof = {c2_cc_3a/(n_cc-1):.2f}) | delta_BIC = {dbic_cc:+.2f}")

    # 2. SLABE GRAVITACNE SOSOVKOVANIE S8 (KiDS / DES / HSC)
    S8_l = SIGMA8_PLANCK * np.sqrt(OM_LCDM_LOCKED / 0.30)
    S8_3a = SIGMA8_PLANCK * np.sqrt(OM_V3A_LOCKED / 0.30)

    print("\n2. SLABE GRAVITACNE SOSOVKOVANIE (DES Y3, KiDS-1000, KiDS-Legacy, HSC Y3):")
    print(f"  Predpovedane S8: LCDM = {S8_l:.4f} vs. v3a = {S8_3a:.4f} (bez jedineho noveho parametra)")
    print("-" * 94)
    print(f"{'Katalog sosovkovania':<22} | {'Meranie S8':<15} | {'Napatie LCDM':<14} | {'Napatie v3a':<14} | {'Zlepsenie'}")
    print("-" * 94)

    c2_wl_l, c2_wl_3a = 0.0, 0.0
    for name, s8_obs, s8_err in WEAK_LENSING_PROBES:
        t_l = abs(S8_l - s8_obs) / s8_err
        t_3a = abs(S8_3a - s8_obs) / s8_err
        c2_wl_l += t_l**2
        c2_wl_3a += t_3a**2
        print(f"{name:<22} | {s8_obs:.3f} +- {s8_err:.3f} | {t_l:8.2f} sigma | {t_3a:8.2f} sigma | {t_l - t_3a:+.2f} sigma")

    dbic_wl = c2_wl_3a - c2_wl_l
    print("-" * 94)
    print(f"  SUHRN SOSOVKOVANIA (4 katalogy) : chi2_LCDM = {c2_wl_l:.2f} vs. chi2_v3a = {c2_wl_3a:.2f} -> delta_BIC = {dbic_wl:+.2f}")
    print(f"  SPOLU CHRONOMETRE + SOSOVKOVANIE: delta_BIC = {dbic_cc + dbic_wl:+.2f}")
    print("=" * 94)

if __name__ == "__main__":
    run_independent_pc_tests()
