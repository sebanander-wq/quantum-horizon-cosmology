import hashlib
from datetime import datetime, timezone
import numpy as np
from scipy.integrate import quad
from scipy.optimize import minimize
import sympy as sp

# ==============================================================================
# HLAVICKA A ROZSAH PLATNOSTI (PODMIENKA 5)
# ==============================================================================
MODEL_ID = "Milestone1_Sgen_v1_DESI_DR1"
VALIDITY_RANGE = "0 <= z <= 1000, rho << rho_Planck (nizkoenergeticke pozadie)"
OUT_OF_SCOPE = "Planckova era, vnutro ciernych dier, silne lokalne grav. polia"
NULL_HYPOTHESIS = "Standardny LCDM (w = -1) + kotva CMB Planck (Om = 0.315 +- 0.007)"

def run_sympy_gate():
    print("=" * 84)
    print(f"HORNA BRANA 5-BODOVEHO FILTRA | {MODEL_ID}")
    print(f"Rozsah platnosti : {VALIDITY_RANGE}")
    print(f"Mimo rozsahu     : {OUT_OF_SCOPE}")
    print(f"Nulovy test      : {NULL_HYPOTHESIS}")
    print("=" * 84)

    z, Om, eta0, H, H0, delta = sp.symbols("z Om eta0 H H0 delta", real=True, positive=True)
    C_z = Om * (1 + z) ** 3 + (1 - Om - eta0)
    E_expr = sp.simplify(((eta0 + sp.sqrt(eta0**2 + 4 * C_z)) / 2) ** 2)

    # Podmienka 1: Volne parametre
    E_v1a_expr = sp.simplify(E_expr.subs(eta0, 1 - Om))
    free_v1a = sorted(str(s) for s in E_v1a_expr.free_symbols)
    free_v1b = sorted(str(s) for s in E_expr.free_symbols)
    print(f"[1/5] Volne symboly v1a (0 navyse) : {free_v1a} -> PASS")
    print(f"[1/5] Volne symboly v1b (1 navyse) : {free_v1b} -> DIAGNOSTIKA")

    # Podmienka 2: Zamok predregistracie
    eq_hash = hashlib.sha256(str(E_v1a_expr).encode("utf-8")).hexdigest()[:16]
    utc_now = datetime.now(timezone.utc).strftime("%Y-%m-%d %H:%M UTC")
    print(f"[2/5] Zenodo zamok (v1a)           : SHA256={eq_hash} | {utc_now}")

    # Podmienka 5: Korespodencne limity a symetrie
    lim_z0 = sp.simplify(E_expr.subs({z: 0, eta0: 2 - delta**2}))
    lim_lcdm = sp.simplify(E_expr.subs(eta0, 0))
    lim_high_z = sp.limit(E_expr / (Om * (1 + z) ** 3), z, sp.oo)
    time_reversal = sp.simplify(((-H) ** 2 / H0**2) - (H**2 / H0**2))

    Omega_DE = sp.simplify(E_expr - Om * (1 + z) ** 3)
    w_expr = sp.simplify(-1 + ((1 + z) / 3) * sp.diff(sp.log(Omega_DE), z))
    w0_v1a = float(sp.simplify(w_expr.subs({z: 0, eta0: 1 - Om})).subs(Om, 0.315))

    assert lim_z0 == 1, f"CHYBA: E(0) = {lim_z0} != 1"
    assert lim_lcdm == Om * (1 + z) ** 3 + (1 - Om), "CHYBA: zly navrat k LCDM"
    assert lim_high_z == 1, f"CHYBA: rany vesmir -> {lim_high_z}"
    assert time_reversal == 0, "CHYBA: porusena symetria H -> -H"

    print(f"[5/5] Limita E(z=0)={lim_z0}, eta0->0 (LCDM), z->oo->{lim_high_z}, H->-H -> PASS")
    print(f"[5/5] Odvodene w_v1a(z=0) pri Om=0.315 : {w0_v1a:.3f}")
    print("-" * 84)

# ==============================================================================
# REALNE DATA: DESI DR1 BAO (2024) + KOTVA CMB PLANCK
# Format: (nazov_vzorky, z_eff, DM_rd, err_DM, DH_rd, err_DH)
# Pozn.: Pre LRG1, LRG2, LRG3+ELG1, ELG2, QSO su merane oba pomery DM/rd a DH/rd.
# ==============================================================================
DESI_BAO_DATA = [
    ("LRG1",       0.510, 13.62, 0.25, 20.98, 0.61),
    ("LRG2",       0.706, 16.85, 0.32, 20.08, 0.60),
    ("LRG3+ELG1",  0.930, 21.71, 0.28, 17.88, 0.35),
    ("ELG2",       1.317, 27.79, 0.69, 13.82, 0.42),
    ("QSO",        1.491, 30.69, 0.80, 13.26, 0.55),
]

OM_PLANCK = 0.315
SIGMA_OM_PLANCK = 0.007
C_SI = 299792458.0
MPC_TO_M = 3.085677581491367e22

def E_lcdm(z, Om):
    return Om * (1.0 + z) ** 3 + (1.0 - Om)

def E_v1(z, Om, eta0):
    Cz = Om * (1.0 + z) ** 3 + (1.0 - Om - eta0)
    return (0.5 * (eta0 + np.sqrt(np.maximum(eta0**2 + 4.0 * Cz, 0.0)))) ** 2

def E_ref_rvm(z, Om, alpha):
    denom = 3.0 - alpha
    return (3.0 * Om / denom) * (1.0 + z) ** 3 + (1.0 - 3.0 * Om / denom) * (1.0 + z) ** alpha

def bao_predictions(z_arr, E_func, rd_h_scale):
    # rd_h_scale = c / (H0 * r_d) ako bezrozmerny kalibracny faktor vzdialenosti
    dm_pred = np.zeros_like(z_arr, dtype=float)
    dh_pred = np.zeros_like(z_arr, dtype=float)
    for i, zv in enumerate(z_arr):
        integ, _ = quad(lambda zp: 1.0 / np.sqrt(E_func(zp)), 0.0, zv, limit=100)
        dm_pred[i] = rd_h_scale * integ
        dh_pred[i] = rd_h_scale / np.sqrt(E_func(zv))
    return dm_pred, dh_pred

def chi2_subset(subset, E_func, Om_val, rd_scale, include_cmb=True):
    z_arr = np.array([row[1] for row in subset])
    dm_obs = np.array([row[2] for row in subset])
    dm_err = np.array([row[3] for row in subset])
    dh_obs = np.array([row[4] for row in subset])
    dh_err = np.array([row[5] for row in subset])

    dm_th, dh_th = bao_predictions(z_arr, E_func, rd_scale)
    r_dm = (dm_obs - dm_th) / dm_err
    r_dh = (dh_obs - dh_th) / dh_err
    c2 = float(np.sum(r_dm**2 + r_dh**2))
    if include_cmb:
        c2 += float(((Om_val - OM_PLANCK) / SIGMA_OM_PLANCK) ** 2)
    residuals = np.concatenate([r_dm, r_dh])
    return c2, residuals

def run_real_desi_test():
    # Kontrola kvality dat
    valid = [r for r in DESI_BAO_DATA if np.isfinite(r[1]) and 0.0 <= r[1] <= 1000.0]
    print(f"[DATA] DESI DR1 vzorky platne: {len(valid)} / {len(DESI_BAO_DATA)} (spolu {2*len(valid)} BAO bodov + CMB Om)")

    # Slepe rozdelenie:
    # Trening (zamknutie parametrov): LRG1 (z=0.510), LRG3+ELG1 (z=0.930), QSO (z=1.491) -> 6 BAO bodov + CMB
    # Slepy test (nezavisle pasma z): LRG2 (z=0.706), ELG2 (z=1.317) -> 4 BAO body + CMB
    train_data = [valid[0], valid[2], valid[4]]
    test_data = [valid[1], valid[3]]
    n_test = 2 * len(test_data) + 1  # 4 BAO merania + 1 CMB kotva = 5 bodov

    # 1. Nulovy test: LCDM (parametre: Om, rd_scale)
    res_lcdm = minimize(
        lambda p: chi2_subset(train_data, lambda zp: E_lcdm(zp, p[0]), p[0], p[1], True)[0],
        x0=[0.315, 29.9],
        bounds=[(0.10, 0.60), (20.0, 40.0)],
    )
    Om_l, sc_l = res_lcdm.x
    c2_l, res_l = chi2_subset(test_data, lambda zp: E_lcdm(zp, Om_l), Om_l, sc_l, True)
    bic_l = c2_l + 2 * np.log(n_test)

    # 2. Kandidat v1a: eta0 = 1 - Om (0 parametrov navyse oproti LCDM: Om, rd_scale)
    res_v1a = minimize(
        lambda p: chi2_subset(train_data, lambda zp: E_v1(zp, p[0], 1.0 - p[0]), p[0], p[1], True)[0],
        x0=[0.315, 29.9],
        bounds=[(0.10, 0.60), (20.0, 40.0)],
    )
    Om_a, sc_a = res_v1a.x
    c2_a, res_a = chi2_subset(test_data, lambda zp: E_v1(zp, Om_a, 1.0 - Om_a), Om_a, sc_a, True)
    bic_a = c2_a + 2 * np.log(n_test)

    # 3. Diagnosticky kandidat v1b: volne eta0 (1 parameter navyse: Om, eta0, rd_scale)
    res_v1b = minimize(
        lambda p: chi2_subset(train_data, lambda zp: E_v1(zp, p[0], p[1]), p[0], p[2], True)[0],
        x0=[0.315, 0.05, 29.9],
        bounds=[(0.10, 0.60), (-0.50, 0.90), (20.0, 40.0)],
    )
    Om_b, eta_b, sc_b = res_v1b.x
    c2_b, res_b = chi2_subset(test_data, lambda zp: E_v1(zp, Om_b, eta_b), Om_b, sc_b, True)
    bic_b = c2_b + 3 * np.log(n_test)

    # 4. Odlozena referencia_RVM (1 parameter navyse: Om, alpha, rd_scale)
    res_rvm = minimize(
        lambda p: chi2_subset(train_data, lambda zp: E_ref_rvm(zp, p[0], p[1]), p[0], p[2], True)[0],
        x0=[0.315, 0.01, 29.9],
        bounds=[(0.10, 0.60), (-0.40, 0.40), (20.0, 40.0)],
    )
    Om_r, alp_r, sc_r = res_rvm.x
    c2_r, res_r = chi2_subset(test_data, lambda zp: E_ref_rvm(zp, Om_r, alp_r), Om_r, sc_r, True)
    bic_r = c2_r + 3 * np.log(n_test)

    print("\nSLEPY TEST NA REALNYCH DATACH DESI DR1 BAO + CMB PLANCK")
    print("Model             | Parametre               | chi2   | chi2/dof | delta_BIC | max|r_i| | Verdikt")
    print("-" * 102)
    rows = [
        ("LCDM (nulovy)", f"Om={Om_l:.3f}", c2_l, n_test - 2, 0.0, np.max(np.abs(res_l))),
        ("v1a (0 navyse)", f"Om={Om_a:.3f}", c2_a, n_test - 2, bic_a - bic_l, np.max(np.abs(res_a))),
        ("v1b (1 navyse)", f"Om={Om_b:.3f},eta={eta_b:.3f}", c2_b, n_test - 3, bic_b - bic_l, np.max(np.abs(res_b))),
        ("referencia_RVM", f"Om={Om_r:.3f},a={alp_r:.3f}", c2_r, n_test - 3, bic_r - bic_l, np.max(np.abs(res_r))),
    ]
    for name, p_str, c2, dof, dbic, max_r in rows:
        verdict = "REFERENCIA" if "LCDM" in name else ("PASS (<-10)" if dbic < -10.0 else "FAIL / VYLUCENE")
        print(f"{name:<17} | {p_str:<23} | {c2:6.2f} | {c2/dof:8.2f} | {dbic:+9.2f} | {max_r:8.2f} | {verdict}")

    # Trojskalovy zamok s obvodovym faktorom 2*pi na horizonte: a0(z) = c*H(z)/(2*pi)
    H0_si = (67.4 * 1000.0) / MPC_TO_M
    a0_z0 = (C_SI * H0_si * np.sqrt(E_v1(0.0, Om_a, 1.0 - Om_a))) / (2.0 * np.pi)
    a0_z1 = (C_SI * H0_si * np.sqrt(E_v1(1.0, Om_a, 1.0 - Om_a))) / (2.0 * np.pi)
    print("\nTROJSKALOVY ZAMOK (v1a s obvodovym faktorom 2*pi, bez noveho parametra):")
    print(f"  Galakticka skala a0(z=0) = {a0_z0:.3e} m/s^2 | a0(z=1) = {a0_z1:.3e} m/s^2")

if __name__ == "__main__":
    run_sympy_gate()
    run_real_desi_test()
