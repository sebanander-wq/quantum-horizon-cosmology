import numpy as np
from scipy.integrate import quad

# ==============================================================================
# PRED-DEVANA TEST RELIKTNEHO ZIARENIA CMB (PLANCK AKUSTICKY UHOL 100 * theta_*)
# ==============================================================================
# Meranie druzice Planck 2018 (najpresnejsie cislo v kozmologii: 0.03 % presnost!)
THETA_STAR_PLANCK = 1.04110   # 100 * theta_*
SIGMA_THETA_PLANCK = 0.00031  # 1-sigma neistota Planck

# Fixne standardne parametre raneho vesmiru (ziadne ladenie na v3a!)
H0 = 67.4
h = H0 / 100.0
OM_B = 0.02237 / (h**2)
OM_GAMMA = 2.469e-5 / (h**2)
N_EFF = 3.046
OM_R = OM_GAMMA * (1.0 + 0.2271 * N_EFF)
Z_STAR = 1089.92  # Cerveny posun posledneho rozptylu (rekombinacia)

def E2_lcdm(z, Om):
    Ol = 1.0 - Om - OM_R
    return OM_R * (1.0 + z)**4 + Om * (1.0 + z)**3 + Ol

def E2_v4a(z, Om):
    Ol = 1.0 - Om - OM_R
    return OM_R * (1.0 + z)**4 + Om * (1.0 + z)**3 + Ol * (1.0 + (Om / 3.0) * (z / (1.0 + z)))

def E2_v3a(z, Om):
    Ol = 1.0 - Om - OM_R
    return OM_R * (1.0 + z)**4 + Om * (1.0 + z)**3 + Ol * (1.0 + (Om / 3.0) * np.log1p(z))

def sound_horizon_and_theta(E2_func, Om):
    # Zvukovy horizont r_s(z_*) v jednotkach c / H0 (bezrozmerne)
    def cs_over_E(z):
        R_b = (3.0 * OM_B) / (4.0 * OM_GAMMA * (1.0 + z))
        cs = 1.0 / np.sqrt(3.0 * (1.0 + R_b))
        return cs / np.sqrt(E2_func(z, Om))

    rs_dimless, _ = quad(cs_over_E, Z_STAR, 1e6, epsrel=1e-9, limit=200)
    dm_dimless, _ = quad(lambda z: 1.0 / np.sqrt(E2_func(z, Om)), 0.0, Z_STAR, epsrel=1e-9, limit=200)
    theta_100 = 100.0 * (rs_dimless / dm_dimless)
    return rs_dimless, dm_dimless, theta_100

def run_cmb_check():
    print("=" * 90)
    print("SKUSKA OHNOM PRE DEVANU: AKUSTICKY UHOL RELIKTNEHO ZIARENIA CMB (PLANCK 100*theta_*)")
    print(f"Observacny ciel Planck 2018 : 100 * theta_* = {THETA_STAR_PLANCK:.5f} +- {SIGMA_THETA_PLANCK:.5f}")
    print("=" * 90)

    # 1. Referencny LCDM (Planck Om = 0.3150)
    rs_l, dm_l, th_l = sound_horizon_and_theta(E2_lcdm, 0.3150)
    sig_l = abs(th_l - THETA_STAR_PLANCK) / SIGMA_THETA_PLANCK

    # 2. Kandidat v3a so zamknutym Om = 0.3176 z Pantheon+ (0 volnych param. navyse!)
    rs_3a, dm_3a, th_3a = sound_horizon_and_theta(E2_v3a, 0.3176)
    rs_4a, dm_4a, th_4a = sound_horizon_and_theta(E2_v4a, 0.3176)
    sig_3a = abs(th_3a - THETA_STAR_PLANCK) / SIGMA_THETA_PLANCK

    print(f"{'Model':<26} | {'Om':<7} | {'100 * theta_*':<13} | {'Odchylka':<10} | {'Napatie (sigma)'}")
    print("-" * 80)
    print(f"{'LCDM (Planck referencia)':<26} | {0.3150:<7.4f} | {th_l:<13.5f} | {th_l - THETA_STAR_PLANCK:+10.5f} | {sig_l:6.2f} sigma")
    print(f"{'v3a (log, Om=0.3176)':<26} | {0.3176:<7.4f} | {th_3a:<13.5f} | {th_3a - th_l:+10.5f} vs LCDM"); print(f"{'v4a (saturovana z/(1+z))':<26} | {0.3176:<7.4f} | {th_4a:<13.5f} | {th_4a - th_l:+10.5f} vs LCDM")
    print("-" * 80)

    if sig_3a < 2.0:
        print("VERDIKT: v3a DRZI AJ AKUSTICKE VRCHOLY CMB (< 2 sigma) -> PRIPRAVENE NA DEVANU!")
    else:
        print("VERDIKT: v3a POSUVA AKUSTICKY UHOL CMB (> 2 sigma) -> VYTIHNUT SATUROVANU ZALOHU v4!")

if __name__ == "__main__":
    run_cmb_check()
