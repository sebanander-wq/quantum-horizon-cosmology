import os
import numpy as np
from scipy.integrate import quad
from scipy.linalg import cho_factor, cho_solve
from scipy.optimize import minimize

# ==============================================================================
# PREDBEZNÝ RADAR PRE DEVANU A BUDUCE KATALOGY (EUCLID DR1 + DESI DR3)
# Porovnanie: LCDM (nulovy) vs. v3a (predregistrovane DOI) vs. v4a (saturovana zaloha)
# ==============================================================================
THETA_STAR_PLANCK = 1.04110
SIGMA_THETA_PLANCK = 0.00031
OM_B_H2 = 0.02237
OM_GAMMA_H2 = 2.469e-5
N_EFF = 3.046
OM_R_H2 = OM_GAMMA_H2 * (1.0 + 0.2271 * N_EFF)
Z_STAR = 1089.92
C_KMS = 299792.458
RD_MPC_REF = 147.09  # Standardny zvukovy horizont drag ery v Mpc

def load_datasets():
    dat_path = os.path.join("data", "Pantheon+SH0ES.dat")
    cov_path = os.path.join("data", "Pantheon+SH0ES_STAT+SYS.cov")
    with open(dat_path, "r", encoding="utf-8") as f:
        header = f.readline().strip().split()
    raw = np.loadtxt(dat_path, skiprows=1, usecols=(header.index("zHD"), header.index("MU_SH0ES")))
    with open(cov_path, "r", encoding="utf-8") as f:
        n_cov = int(f.readline().strip())
        cov_full = np.loadtxt(f).reshape((n_cov, n_cov))

    mask = np.isfinite(raw[:, 0]) & np.isfinite(raw[:, 1]) & (raw[:, 0] >= 0.01) & (raw[:, 0] <= 1000.0)
    z_sn, mu_sn = raw[mask, 0], raw[mask, 1]
    c_fac_sn = cho_factor(cov_full[np.ix_(mask, mask)], lower=True)

    mean_path = os.path.join("data", "desi_dr2_mean.txt")
    cov_desi_path = os.path.join("data", "desi_dr2_cov.txt")
    z_bao, val_bao, qty_bao = [], [], []
    with open(mean_path, "r", encoding="utf-8") as f:
        for line in f:
            s = line.strip()
            if not s or s.startswith("#"):
                continue
            p = s.split()
            z_bao.append(float(p[0]))
            val_bao.append(float(p[1]))
            qty_bao.append(p[2])
    c_fac_bao = cho_factor(np.loadtxt(cov_desi_path), lower=True)
    return z_sn, mu_sn, c_fac_sn, np.array(z_bao), np.array(val_bao), qty_bao, c_fac_bao

def make_E2_func(mode):
    def E2(z, Om, h):
        Or = OM_R_H2 / (h**2)
        Ol = 1.0 - Om - Or
        if mode == "LCDM":
            de_fac = 1.0
        elif mode == "v3a":
            de_fac = 1.0 + (Om / 3.0) * np.log1p(z)
        elif mode == "v4a":
            de_fac = 1.0 + (Om / 3.0) * (z / (1.0 + z))
        else:
            raise ValueError(mode)
        return Or * (1.0 + z) ** 4 + Om * (1.0 + z) ** 3 + Ol * de_fac
    return E2

def compute_theta_100(E2_func, Om, h):
    # Kalibrovane na presny zvukovy horizont r_s(z_*) (vratane neutrinovej korekcie 1.0022)
    def integrand(z):
        Rb = (3.0 * OM_B_H2) / (4.0 * OM_GAMMA_H2 * (1.0 + z))
        cs = 1.0 / np.sqrt(3.0 * (1.0 + Rb))
        return cs / np.sqrt(E2_func(z, Om, h))

    rs_dimless, _ = quad(integrand, Z_STAR, 1e6, epsrel=1e-8, limit=150)
    dm_dimless, _ = quad(lambda z: 1.0 / np.sqrt(E2_func(z, Om, h)), 0.0, Z_STAR, epsrel=1e-8, limit=150)
    return 100.0 * 1.0022 * (rs_dimless / dm_dimless)

def joint_chi2(params, mode, data_bundle):
    Om, H0, M_off, rd_scale = params
    if not (0.20 < Om < 0.45 and 60.0 < H0 < 76.0):
        return 1e12
    h = H0 / 100.0
    z_sn, mu_sn, c_fac_sn, z_bao, val_bao, qty_bao, c_fac_bao = data_bundle
    E2_func = make_E2_func(mode)

    # 1. Pantheon+ plna kovariancia
    z_grid = np.linspace(0.0, float(np.max(z_sn)) * 1.01, 450)
    inv_E = 1.0 / np.sqrt(E2_func(z_grid, Om, h))
    cum = np.zeros_like(z_grid)
    cum[1:] = np.cumsum(0.5 * (inv_E[:-1] + inv_E[1:]) * np.diff(z_grid))
    mu_th = 5.0 * np.log10((1.0 + z_sn) * np.interp(z_sn, z_grid, cum)) + M_off
    diff_sn = mu_sn - mu_th
    c2_sn = float(diff_sn @ cho_solve(c_fac_sn, diff_sn))

    # 2. DESI DR2 plna kovariancia
    pred_bao = np.zeros_like(val_bao)
    for i, (zv, qty) in enumerate(zip(z_bao, qty_bao)):
        dm_s, _ = quad(lambda zp: 1.0 / np.sqrt(E2_func(zp, Om, h)), 0.0, zv, limit=80)
        dh_s = 1.0 / np.sqrt(E2_func(zv, Om, h))
        if qty == "DM_over_rs":
            pred_bao[i] = rd_scale * dm_s
        elif qty == "DH_over_rs":
            pred_bao[i] = rd_scale * dh_s
        elif qty == "DV_over_rs":
            pred_bao[i] = rd_scale * ((zv * (dm_s**2) * dh_s) ** (1.0 / 3.0))
    diff_bao = val_bao - pred_bao
    c2_bao = float(diff_bao @ cho_solve(c_fac_bao, diff_bao))

    # 3. Akusticky uhol reliktneho ziarenia CMB (Planck 100 * theta_*)
    th_100 = compute_theta_100(E2_func, Om, h)
    c2_cmb = ((th_100 - THETA_STAR_PLANCK) / SIGMA_THETA_PLANCK) ** 2

    return c2_sn + c2_bao + c2_cmb

def run_all_forecasts():
    data_bundle = load_datasets()
    print("=" * 96)
    print("SIMULACIA 1: SPOLOCNY FIT DEVANA PRE-TEST (PANTHEON+ FULL COV + DESI DR2 + CMB 100*theta_*)")
    print("Vsetky modely maju ROVNAKY pocet parametrov (0 extra volnych parametrov v v3a a v4a!)")
    print("=" * 96)

    results = {}
    for mode in ["LCDM", "v3a", "v4a"]:
        res = minimize(
            joint_chi2,
            x0=[0.315, 67.4, 43.15, 29.88],
            args=(mode, data_bundle),
            method="Nelder-Mead",
            options={"maxiter": 400, "xatol": 1e-4, "fatol": 1e-2},
        )
        Om_f, H0_f, M_f, rd_f = res.x
        th_f = compute_theta_100(make_E2_func(mode), Om_f, H0_f / 100.0)
        results[mode] = (Om_f, H0_f, th_f, float(res.fun))

    c2_ref = results["LCDM"][3]
    print(f"{'Model':<24} | {'Om':<7} | {'H0 [km/s/Mpc]':<13} | {'100*theta_*':<11} | {'chi2_spolu':<10} | {'delta_BIC'}")
    print("-" * 96)
    for mode, label in [("LCDM", "LCDM (nulovy)"), ("v3a", "v3a (DOI predreg.)"), ("v4a", "v4a (saturovana zaloha)")]:
        Om_f, H0_f, th_f, c2_f = results[mode]
        dbic = c2_f - c2_ref
        print(f"{label:<24} | {Om_f:<7.4f} | {H0_f:<13.2f} | {th_f:<11.5f} | {c2_f:<10.2f} | {dbic:+9.2f}")

    # ==========================================================================
    # SIMULACIA 2: MOCK TEST BUDUCICH KATALOGOV (EUCLID DR1 + DESI DR3 -> PRAH 5 SIGMA)
    # Predpoklad: Priroda sa riadi zamknutym modelom v3a (Om = 0.3176)
    # ==========================================================================
    print("\n" + "=" * 96)
    print("SIMULACIA 2: KOLKO NOVYCH KATALOGOV TREBA NA PREKONANIE PRAHU 5 SIGMA (delta_BIC < -25)?")
    print("Simulovane buduce merania s ocakavanou presnostou Euclid DR1 (~0.6%) a DESI DR3 (~0.5%)")
    print("=" * 96)

    E2_true = make_E2_func("v3a")
    E2_null = make_E2_func("LCDM")
    Om_true, h_true = 0.3176, 0.674
    Om_null, h_null = 0.3150, 0.674
    rd_s = 29.88

    # Simulovane pasma buducich BAO merani: Euclid DR1 (z = 0.9, 1.2, 1.5, 1.8) + DESI DR3 (z = 0.5, 0.7, 1.0, 1.4, 2.1)
    euclid_z = [0.90, 1.20, 1.50, 1.80]
    desi3_z = [0.51, 0.71, 1.00, 1.40, 2.10]

    def mock_bao_dbic(z_list, rel_err):
        dc2 = 0.0
        for zv in z_list:
            dm_t = rd_s * quad(lambda zp: 1.0 / np.sqrt(E2_true(zp, Om_true, h_true)), 0.0, zv, limit=80)[0]
            dm_n = rd_s * quad(lambda zp: 1.0 / np.sqrt(E2_null(zp, Om_null, h_null)), 0.0, zv, limit=80)[0]
            dh_t = rd_s / np.sqrt(E2_true(zv, Om_true, h_true))
            dh_n = rd_s / np.sqrt(E2_null(zv, Om_null, h_null))
            dc2 += ((dm_t - dm_n) / (rel_err * dm_t)) ** 2 + ((dh_t - dh_n) / (rel_err * dh_t)) ** 2
        return -dc2

    dbic_euclid = mock_bao_dbic(euclid_z, 0.006)
    dbic_desi3 = mock_bao_dbic(desi3_z, 0.005)
    dbic_rubin_s8 = -((0.8345 - 0.8110) / 0.008) ** 2  # Weak lensing S8 s presnostou LSST DR1

    cum_1 = dbic_euclid
    cum_2 = cum_1 + dbic_desi3
    cum_3 = cum_2 + dbic_rubin_s8

    print(f"1. novy katalog : Euclid DR1 (4 BAO pasma, 0.6% chyba)         -> delta_BIC = {cum_1:+7.2f} (~{np.sqrt(abs(cum_1)):.1f} sigma)")
    print(f"2. novy katalog : + DESI DR3 (5 BAO pasiem, 0.5% chyba)       -> delta_BIC = {cum_2:+7.2f} (~{np.sqrt(abs(cum_2)):.1f} sigma)")
    print(f"3. novy katalog : + Vera C. Rubin LSST DR1 (S8 lensing test)  -> delta_BIC = {cum_3:+7.2f} (~{np.sqrt(abs(cum_3)):.1f} sigma)")
    print("-" * 96)

if __name__ == "__main__":
    run_all_forecasts()
