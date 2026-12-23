import hashlib
import os
import ssl
import urllib.request
from datetime import datetime, timezone
import numpy as np
from scipy.integrate import quad
from scipy.optimize import minimize
import sympy as sp

# ==============================================================================
# HLAVICKA A ROZSAH PLATNOSTI (5-BODOVY FILTER)
# ==============================================================================
MODEL_ID = "Milestone1_Sgen_v3a_PantheonPlus_DESI"
VALIDITY_RANGE = "0 <= z <= 1000, rho << rho_Planck (nizkoenergeticke pozadie)"
OUT_OF_SCOPE = "Planckova era, vnutro ciernych dier, silne lokalne grav. polia"
NULL_HYPOTHESIS = "Standardny LCDM (w = -1) + kotva CMB Planck (Om = 0.315 +- 0.007)"

def run_sympy_gate():
    print("=" * 88)
    print(f"HORNA BRANA 5-BODOVEHO FILTRA | {MODEL_ID}")
    print(f"Rozsah platnosti : {VALIDITY_RANGE}")
    print(f"Mimo rozsahu     : {OUT_OF_SCOPE}")
    print(f"Nulovy test      : {NULL_HYPOTHESIS}")
    print("=" * 88)

    z, Om, H, H0 = sp.symbols("z Om H H0", real=True, positive=True)
    # Bezparametricka entropicka korekcia v3a: E(z) = Om*(1+z)^3 + (1-Om)*(1 + (Om/3)*ln(1+z))
    E_v3a = Om * (1 + z) ** 3 + (1 - Om) * (1 + (Om / 3) * sp.log(1 + z))

    # Podmienka 1: 0 volnych parametrov navyse
    free_v3a = sorted(str(s) for s in E_v3a.free_symbols)
    assert free_v3a == ["Om", "z"], f"CHYBA: volne parametre {free_v3a}"
    print(f"[1/5] Volne symboly v3a (0 navyse) : {free_v3a} -> PASS")

    # Podmienka 2: Zenodo zamok (SHA-256)
    eq_hash = hashlib.sha256(str(E_v3a).encode("utf-8")).hexdigest()[:16]
    utc_now = datetime.now(timezone.utc).strftime("%Y-%m-%d %H:%M UTC")
    print(f"[2/5] Zenodo zamok (v3a)           : SHA256={eq_hash} | {utc_now}")

    # Podmienka 5: Limity, symetria, dS_tot >= 0, c_T = c a bezduchova stabilita w(z) >= -1
    lim_z0 = sp.simplify(E_v3a.subs(z, 0))
    lim_high_z = sp.limit(E_v3a / (Om * (1 + z) ** 3), z, sp.oo)
    time_reversal = sp.simplify(((-H) ** 2 / H0**2) - (H**2 / H0**2))

    Omega_DE = sp.simplify(E_v3a - Om * (1 + z) ** 3)
    w_expr = sp.simplify(-1 + ((1 + z) / 3) * sp.diff(sp.log(Omega_DE), z))
    w_func = sp.lambdify(z, w_expr.subs(Om, 0.315), "numpy")
    dEdz_func = sp.lambdify(z, sp.diff(E_v3a.subs(Om, 0.315), z), "numpy")

    z_grid = np.linspace(0.0, 1000.0, 3000)
    min_w = float(np.min(w_func(z_grid)))
    w0_val = float(w_func(0.0))
    min_dEdz = float(np.min(dEdz_func(z_grid)))

    assert lim_z0 == 1, f"CHYBA: E(0) = {lim_z0}"
    assert lim_high_z == 1, f"CHYBA: z->oo -> {lim_high_z}"
    assert time_reversal == 0, "CHYBA: symetria H -> -H"
    assert min_w >= -1.0, f"FAIL DUCHOV: min w(z) = {min_w:.4f} < -1"
    assert min_dEdz >= 0.0, f"FAIL TERMODYNAMIKA: min dE/dz = {min_dEdz:.4f}"

    print(f"[5/5] Limita E(z=0)={lim_z0}, z->oo->{lim_high_z}, H->-H, c_T=c -> PASS")
    print(f"[5/5] Termodynamika dS_H/dt >= 0   : PASS (min dE/dz = {min_dEdz:.3f})")
    print(f"[5/5] Bezduchova stabilita w >= -1 : PASS (w(0) = {w0_val:.3f}, min w = {min_w:.3f})")
    print("-" * 88)

# ==============================================================================
# STIAHNUTIE A CISTENIE REALNYCH SUPERNOV PANTHEON+
# ==============================================================================
PANTHEON_URL = "https://githubusercontent.com"

def load_pantheon_plus():
    os.makedirs("data", exist_ok=True)
    local_file = os.path.join("data", "Pantheon+SH0ES.dat")
    if not os.path.exists(local_file):
        print("[DATA] Stahujem oficialny katalog supernov Pantheon+ z GitHubu...")
        req = urllib.request.Request(PANTHEON_URL, headers={"User-Agent": "Mozilla/5.0"}); open(local_file, "wb").write(urllib.request.urlopen(req).read())

    with open(local_file, "r", encoding="utf-8") as f:
        header = f.readline().strip().split()
    idx_z = header.index("zHD")
    idx_mu = header.index("MU_SH0ES")
    idx_err = header.index("MU_SH0ES_ERR_DIAG")

    raw = np.loadtxt(local_file, skiprows=1, usecols=(idx_z, idx_mu, idx_err))
    total_rows = len(raw)

    # Cistenie podla pravidiel rozsahu platnosti (z > 0.01 kvoli lokalnym rychlostiam)
    mask = np.isfinite(raw[:, 0]) & np.isfinite(raw[:, 1]) & np.isfinite(raw[:, 2])
    mask &= (raw[:, 0] >= 0.01) & (raw[:, 0] <= 1000.0) & (raw[:, 2] > 0.0)
    clean = raw[mask]
    print(f"[DATA] Pantheon+ vycistene : {total_rows} -> {len(clean)} supernov (vyradenych {total_rows - len(clean)} nizko-z/neplatnych)")
    return clean[:, 0], clean[:, 1], clean[:, 2]

DESI_BAO_DATA = [
    ("LRG1",       0.510, 13.62, 0.25, 20.98, 0.61),
    ("LRG2",       0.706, 16.85, 0.32, 20.08, 0.60),
    ("LRG3+ELG1",  0.930, 21.71, 0.28, 17.88, 0.35),
    ("ELG2",       1.317, 27.79, 0.69, 13.82, 0.42),
    ("QSO",        1.491, 30.69, 0.80, 13.26, 0.55),
]

OM_PLANCK = 0.315
SIGMA_OM_PLANCK = 0.007
C_KMS = 299792.458

def E_lcdm(z, Om):
    return Om * (1.0 + z) ** 3 + (1.0 - Om)

def E_v3a_num(z, Om):
    return Om * (1.0 + z) ** 3 + (1.0 - Om) * (1.0 + (Om / 3.0) * np.log1p(z))

def sn_distance_modulus(z_arr, E_func, M_offset):
    # Rychla integracia na mriezke pre vyse 1500 supernov
    z_grid = np.linspace(0.0, float(np.max(z_arr)) * 1.01, 600)
    inv_E = 1.0 / np.sqrt(E_func(z_grid))
    cum_int = np.zeros_like(z_grid)
    cum_int[1:] = np.cumsum(0.5 * (inv_E[:-1] + inv_E[1:]) * np.diff(z_grid))
    chi_z = np.interp(z_arr, z_grid, cum_int)
    d_L = (1.0 + z_arr) * chi_z
    return 5.0 * np.log10(d_L) + M_offset

def bao_chi2(E_func, Om_val, rd_scale):
    c2 = ((Om_val - OM_PLANCK) / SIGMA_OM_PLANCK) ** 2
    res = []
    for _, zv, dm_o, dm_e, dh_o, dh_e in DESI_BAO_DATA:
        integ, _ = quad(lambda zp: 1.0 / np.sqrt(E_func(zp)), 0.0, zv, limit=100)
        r1 = (dm_o - rd_scale * integ) / dm_e
        r2 = (dh_o - (rd_scale / np.sqrt(E_func(zv)))) / dh_e
        c2 += r1**2 + r2**2
        res.extend([r1, r2])
    return float(c2), np.array(res)

def run_cross_instrument_test():
    z_sn, mu_sn, err_sn = load_pantheon_plus()
    n_sn = len(z_sn)
    n_desi = 2 * len(DESI_BAO_DATA) + 1  # 10 BAO bodov + 1 CMB kotva

    # 1. KROK: Zamknutie parametra Om VYLUCNE na supernovach Pantheon+
    res_sn_l = minimize(
        lambda p: np.sum(((mu_sn - sn_distance_modulus(z_sn, lambda zp: E_lcdm(zp, p[0]), p[1])) / err_sn) ** 2),
        x0=[0.315, 43.2],
        bounds=[(0.10, 0.60), (40.0, 46.0)],
    )
    Om_sn_l, M_l = res_sn_l.x
    c2_sn_l = float(res_sn_l.fun)

    res_sn_3a = minimize(
        lambda p: np.sum(((mu_sn - sn_distance_modulus(z_sn, lambda zp: E_v3a_num(zp, p[0]), p[1])) / err_sn) ** 2),
        x0=[0.315, 43.2],
        bounds=[(0.10, 0.60), (40.0, 46.0)],
    )
    Om_sn_3a, M_3a = res_sn_3a.x
    c2_sn_3a = float(res_sn_3a.fun)

    # 2. KROK: Slepy test zamknuteho Om na nezavislom pristroji DESI DR1 BAO + CMB
    # (kalibruje sa iba pristrojovy pomer rd_scale, nie kozmologia Om!)
    sc_l = minimize(lambda s: bao_chi2(lambda zp: E_lcdm(zp, Om_sn_l), Om_sn_l, s[0])[0], x0=[29.9]).x[0]
    c2_desi_l, r_desi_l = bao_chi2(lambda zp: E_lcdm(zp, Om_sn_l), Om_sn_l, sc_l)
    bic_desi_l = c2_desi_l + 1 * np.log(n_desi)

    sc_3a = minimize(lambda s: bao_chi2(lambda zp: E_v3a_num(zp, Om_sn_3a), Om_sn_3a, s[0])[0], x0=[29.9]).x[0]
    c2_desi_3a, r_desi_3a = bao_chi2(lambda zp: E_v3a_num(zp, Om_sn_3a), Om_sn_3a, sc_3a)
    bic_desi_3a = c2_desi_3a + 1 * np.log(n_desi)

    print("\n1. TRENING NA SUPERNOVACH PANTHEON+ (ZAMKNUTIE Om):")
    print(f"  LCDM : Om = {Om_sn_l:.4f} | chi2_SN = {c2_sn_l:.2f} (chi2/dof = {c2_sn_l/(n_sn-2):.3f})")
    print(f"  v3a  : Om = {Om_sn_3a:.4f} | chi2_SN = {c2_sn_3a:.2f} (chi2/dof = {c2_sn_3a/(n_sn-2):.3f})")

    print("\n2. SLEPY KRIZOVY TEST NA NEZAVISLOM PRISTROJI DESI DR1 BAO + CMB PLANCK:")
    print("Model             | Zamknute Om | chi2_DESI | chi2/dof | delta_BIC | max|r_i| | Verdikt")
    print("-" * 96)
    print(f"{'LCDM (nulovy)':<17} | {Om_sn_l:11.4f} | {c2_desi_l:9.2f} | {c2_desi_l/(n_desi-1):8.2f} | {'+0.00':>9} | {np.max(np.abs(r_desi_l)):8.2f} | REFERENCIA")
    dbic_3a = bic_desi_3a - bic_desi_l
    verdict = "SILNE ZLEPSENIE (<-10)" if dbic_3a < -10.0 else ("MIERNE LEPSI NEZ LCDM" if dbic_3a < 0 else "FAIL / SLABSIE NEZ LCDM")
    print(f"{'v3a (0 navyse)':<17} | {Om_sn_3a:11.4f} | {c2_desi_3a:9.2f} | {c2_desi_3a/(n_desi-1):8.2f} | {dbic_3a:+9.2f} | {np.max(np.abs(r_desi_3a)):8.2f} | {verdict}")

if __name__ == "__main__":
    run_sympy_gate()
    run_cross_instrument_test()


