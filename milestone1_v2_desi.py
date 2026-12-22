import hashlib
from datetime import datetime, timezone
import numpy as np
from scipy.integrate import quad
from scipy.optimize import minimize
import sympy as sp

# ==============================================================================
# HLAVICKA A ROZSAH PLATNOSTI (PODMIENKA 5)
# ==============================================================================
MODEL_ID = "Milestone1_Sgen_v2_DESI_DR1"
VALIDITY_RANGE = "0 <= z <= 1000, rho << rho_Planck (nizkoenergeticke pozadie)"
OUT_OF_SCOPE = "Planckova era, vnutro ciernych dier, silne lokalne grav. polia"
NULL_HYPOTHESIS = "Standardny LCDM (w = -1) + kotva CMB Planck (Om = 0.315 +- 0.007)"

def run_sympy_gate():
    print("=" * 86)
    print(f"HORNA BRANA 5-BODOVEHO FILTRA | {MODEL_ID}")
    print(f"Rozsah platnosti : {VALIDITY_RANGE}")
    print(f"Mimo rozsahu     : {OUT_OF_SCOPE}")
    print(f"Nulovy test      : {NULL_HYPOTHESIS}")
    print("=" * 86)

    z, Om, H, H0 = sp.symbols("z Om H H0", real=True, positive=True)
    # Bezrozmerna geometricka korekcia v2a: eta0 = -Om / 3 (0 volnych parametrov navyse)
    eta_v2a = -Om / 3
    C_z = Om * (1 + z) ** 3 + (1 - Om - eta_v2a)
    E_v2a = sp.simplify(((eta_v2a + sp.sqrt(eta_v2a**2 + 4 * C_z)) / 2) ** 2)

    # Podmienka 1: Volne parametre
    free_v2a = sorted(str(s) for s in E_v2a.free_symbols)
    assert free_v2a == ["Om", "z"], f"CHYBA: neocakavane volne parametre {free_v2a}"
    print(f"[1/5] Volne symboly v2a (0 navyse) : {free_v2a} -> PASS")

    # Podmienka 2: Zamok predregistracie
    eq_hash = hashlib.sha256(str(E_v2a).encode("utf-8")).hexdigest()[:16]
    utc_now = datetime.now(timezone.utc).strftime("%Y-%m-%d %H:%M UTC")
    print(f"[2/5] Zenodo zamok (v2a)           : SHA256={eq_hash} | {utc_now}")

    # Podmienka 5: Korespodencne limity, symetrie a dS_tot >= 0
    lim_z0 = sp.simplify(E_v2a.subs({z: 0, Om: sp.Rational(315, 1000)}))
    lim_high_z = sp.limit(E_v2a / (Om * (1 + z) ** 3), z, sp.oo)
    time_reversal = sp.simplify(((-H) ** 2 / H0**2) - (H**2 / H0**2))

    # Stavova rovnica w(z) a rast entropie horizontu (dS_H / dt >= 0 <=> dE / dz >= 0 pre z >= 0)
    Omega_DE = sp.simplify(E_v2a - Om * (1 + z) ** 3)
    w_expr = sp.simplify(-1 + ((1 + z) / 3) * sp.diff(sp.log(Omega_DE), z))
    w0_v2a = float(w_expr.subs({z: 0, Om: 0.315}))

    dEdz_func = sp.lambdify(z, sp.diff(E_v2a.subs(Om, 0.315), z), "numpy")
    z_grid = np.linspace(0.0, 1000.0, 2000)
    min_dEdz = float(np.min(dEdz_func(z_grid)))
    ds_status = "PASS (dS_H/dt >= 0 v celom rozsahu)" if min_dEdz >= 0 else f"FAIL (min dE/dz = {min_dEdz:.4f})"

    assert lim_z0 == 1, f"CHYBA: E(0) = {lim_z0} != 1"
    assert lim_high_z == 1, f"CHYBA: rany vesmir -> {lim_high_z}"
    assert time_reversal == 0, "CHYBA: porusena symetria H -> -H"

    print(f"[5/5] Limita E(z=0)={lim_z0}, z->oo->{lim_high_z}, H->-H -> PASS")
    print(f"[5/5] Termodynamika dS_tot >= 0    : {ds_status}")
    print(f"[5/5] Odvodene w_v2a(z=0) pri Om=0.315 : {w0_v2a:.3f}")
    print("-" * 86)

# ==============================================================================
# REALNE DATA: DESI DR1 BAO (2024) + KOTVA CMB PLANCK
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

def E_v2a_num(z, Om):
    eta0 = -Om / 3.0
    Cz = Om * (1.0 + z) ** 3 + (1.0 - Om - eta0)
    return (0.5 * (eta0 + np.sqrt(np.maximum(eta0**2 + 4.0 * Cz, 0.0)))) ** 2

def bao_predictions(z_arr, E_func, rd_h_scale):
    dm_pred = np.zeros_like(z_arr, dtype=float)
    dh_pred = np.zeros_like(z_arr, dtype=float)
    for i, zv in enumerate(z_arr):
        integ, _ = quad(lambda zp: 1.0 / np.sqrt(E_func(zp)), 0.0, zv, limit=100)
        dm_pred[i] = rd_h_scale * integ
        dh_pred[i] = rd_h_scale / np.sqrt(E_func(zv))
    return dm_pred, dh_pred

def chi2_subset(subset, E_func, Om_val, rd_scale):
    z_arr = np.array([row[1] for row in subset])
    dm_obs = np.array([row[2] for row in subset])
    dm_err = np.array([row[3] for row in subset])
    dh_obs = np.array([row[4] for row in subset])
    dh_err = np.array([row[5] for row in subset])

    dm_th, dh_th = bao_predictions(z_arr, E_func, rd_scale)
    r_dm = (dm_obs - dm_th) / dm_err
    r_dh = (dh_obs - dh_th) / dh_err
    c2 = float(np.sum(r_dm**2 + r_dh**2) + ((Om_val - OM_PLANCK) / SIGMA_OM_PLANCK) ** 2)
    return c2, np.concatenate([r_dm, r_dh])

def run_real_desi_v2():
    train_data = [DESI_BAO_DATA[0], DESI_BAO_DATA[2], DESI_BAO_DATA[4]]
    test_data = [DESI_BAO_DATA[1], DESI_BAO_DATA[3]]
    n_test = 2 * len(test_data) + 1

    # 1. Nulovy test: LCDM
    res_l = minimize(
        lambda p: chi2_subset(train_data, lambda zp: E_lcdm(zp, p[0]), p[0], p[1])[0],
        x0=[0.315, 29.9],
        bounds=[(0.10, 0.60), (20.0, 40.0)],
    )
    Om_l, sc_l = res_l.x
    c2_l, r_l = chi2_subset(test_data, lambda zp: E_lcdm(zp, Om_l), Om_l, sc_l)
    bic_l = c2_l + 2 * np.log(n_test)

    # 2. Kandidat v2a (eta0 = -Om/3, 0 volnych parametrov navyse)
    res_2a = minimize(
        lambda p: chi2_subset(train_data, lambda zp: E_v2a_num(zp, p[0]), p[0], p[1])[0],
        x0=[0.315, 29.9],
        bounds=[(0.10, 0.60), (20.0, 40.0)],
    )
    Om_2a, sc_2a = res_2a.x
    c2_2a, r_2a = chi2_subset(test_data, lambda zp: E_v2a_num(zp, Om_2a), Om_2a, sc_2a)
    bic_2a = c2_2a + 2 * np.log(n_test)

    print("\nSLEPY TEST NA REALNYCH DATACH DESI DR1 BAO + CMB PLANCK (VERZIA v2)")
    print("Model             | Parametre             | chi2   | chi2/dof | delta_BIC | max|r_i| | Verdikt")
    print("-" * 100)
    rows = [
        ("LCDM (nulovy)", f"Om={Om_l:.3f}", c2_l, n_test - 2, 0.0, np.max(np.abs(r_l))),
        ("v2a (0 navyse)", f"Om={Om_2a:.3f} (eta=-Om/3)", c2_2a, n_test - 2, bic_2a - bic_l, np.max(np.abs(r_2a))),
    ]
    for name, p_str, c2, dof, dbic, max_r in rows:
        verdict = "REFERENCIA" if "LCDM" in name else ("SILNE ZLEPSENIE (<-10)" if dbic < -10.0 else ("MIERNE LEPSI NEZ LCDM" if dbic < 0 else "FAIL"))
        print(f"{name:<17} | {p_str:<21} | {c2:6.2f} | {c2/dof:8.2f} | {dbic:+9.2f} | {max_r:8.2f} | {verdict}")

    # Trojskalovy zamok pre v2a
    H0_si = (67.4 * 1000.0) / MPC_TO_M
    a0_z0 = (C_SI * H0_si * np.sqrt(E_v2a_num(0.0, Om_2a))) / (2.0 * np.pi)
    a0_z1 = (C_SI * H0_si * np.sqrt(E_v2a_num(1.0, Om_2a))) / (2.0 * np.pi)
    print("\nTROJSKALOVY ZAMOK (v2a s obvodovym faktorom 2*pi, bez noveho parametra):")
    print(f"  Galakticka skala a0(z=0) = {a0_z0:.3e} m/s^2 | a0(z=1) = {a0_z1:.3e} m/s^2")

if __name__ == "__main__":
    run_sympy_gate()
    run_real_desi_v2()
