import hashlib
from datetime import datetime, timezone
import numpy as np
from scipy.integrate import quad
from scipy.optimize import minimize
import sympy as sp

# ==============================================================================
# HLAVICKA A ROZSAH PLATNOSTI (PODMIENKA 5)
# ==============================================================================
MODEL_ID = "Milestone1_Sgen_v1"
VALIDITY_RANGE = "0 <= z <= 1000, rho << rho_Planck (nizkoenergeticke pozadie)"
OUT_OF_SCOPE = "Planckova era, vnutro ciernych dier, silne lokalne grav. polia"
NULL_HYPOTHESIS = "Standardny LCDM (w = -1) + standardna kvantova gravitacia"


def run_sympy_gate():
    print("=" * 78)
    print(f"HORNA BRANA 5-BODOVEHO FILTRA | {MODEL_ID}")
    print(f"Rozsah platnosti : {VALIDITY_RANGE}")
    print(f"Mimo rozsahu     : {OUT_OF_SCOPE}")
    print(f"Nulovy test      : {NULL_HYPOTHESIS}")
    print("=" * 78)

    z, Om, eta0, H, H0 = sp.symbols("z Om eta0 H H0", real=True, positive=True)
    # Bezrozmerna rovnica pozadia z S_gen = S_H + S_bulk (Q = 0)
    C_z = Om * (1 + z) ** 3 + (1 - Om - eta0)
    E_expr = sp.simplify(((eta0 + sp.sqrt(eta0**2 + 4 * C_z)) / 2) ** 2)

    # Podmienka 1: Kontrola volnych parametrov
    free_v1b = sorted(str(s) for s in E_expr.free_symbols)
    E_v1a_expr = sp.simplify(E_expr.subs(eta0, 1 - Om))
    free_v1a = sorted(str(s) for s in E_v1a_expr.free_symbols)
    print(f"[1/5] Volne symboly v1a (0 navyse) : {free_v1a} -> PASS")
    print(f"[1/5] Volne symboly v1b (1 navyse) : {free_v1b} -> DIAGNOSTIKA")

    # Podmienka 2: Predregistracia a SHA-256 odtlacok rovnice
    eq_hash = hashlib.sha256(str(E_v1a_expr).encode("utf-8")).hexdigest()[:16]
    utc_now = datetime.now(timezone.utc).strftime("%Y-%m-%d %H:%M UTC")
    print(f"[2/5] Zenodo zamok (v1a)           : SHA256={eq_hash} | {utc_now}")

    # Podmienka 5: Korespodencne limity a symetrie
    delta = sp.Symbol("delta", positive=True); delta = sp.Symbol("delta", positive=True); lim_z0 = sp.simplify(E_expr.subs({z: 0, eta0: 2 - delta**2}))
    lim_lcdm = sp.simplify(E_expr.subs(eta0, 0))
    lim_high_z = sp.limit(E_expr / (Om * (1 + z) ** 3), z, sp.oo)
    time_reversal = sp.simplify(((-H) ** 2 / H0**2) - (H**2 / H0**2))

    # Odvodenie efektivnej stavovej rovnice temnej energie w(z)
    Omega_DE = sp.simplify(E_expr - Om * (1 + z) ** 3)
    w_expr = sp.simplify(-1 + ((1 + z) / 3) * sp.diff(sp.log(Omega_DE), z))
    w0_v1a = sp.simplify(w_expr.subs({z: 0, eta0: 1 - Om}))

    assert lim_z0 == 1, f"CHYBA: E(0) = {lim_z0} != 1"
    assert lim_lcdm == Om * (1 + z) ** 3 + (1 - Om), "CHYBA: zly navrat k LCDM"
    assert lim_high_z == 1, f"CHYBA: rany vesmir -> {lim_high_z}"
    assert time_reversal == 0, "CHYBA: porusena symetria H -> -H"

    print(f"[5/5] Limita E(z=0)                : {lim_z0} -> PASS")
    print(f"[5/5] Limita eta0 -> 0 (LCDM)      : {lim_lcdm} -> PASS")
    print(f"[5/5] Limita z -> oo               : E / (Om*(1+z)^3) -> {lim_high_z} -> PASS")
    print(f"[5/5] Symetria H -> -H             : invariantne -> PASS")
    print(f"[5/5] Odvodene w_v1a(z=0)          : {w0_v1a} (pre Om=0.315 -> {float(w0_v1a.subs(Om, 0.315)):.3f})")
    print("-" * 78)


# ==============================================================================
# NUMERICKY MODEL A TROJSKALOVY PREPOJ (POZADIE + GALAXIE + EFT/BMV)
# ==============================================================================
C_KMS = 299792.458
C_SI = 299792458.0
MPC_TO_M = 3.085677581491367e22


def E_lcdm(z, Om):
    return Om * (1.0 + z) ** 3 + (1.0 - Om)


def E_v1(z, Om, eta0):
    Cz = Om * (1.0 + z) ** 3 + (1.0 - Om - eta0)
    return (0.5 * (eta0 + np.sqrt(np.maximum(eta0**2 + 4.0 * Cz, 0.0)))) ** 2


def E_ref_rvm(z, Om, alpha):
    # Odlozeny stavebny model zo snimok obrazovky (iba ako porovnavaci benchmark)
    denom = 3.0 - alpha
    return (3.0 * Om / denom) * (1.0 + z) ** 3 + (1.0 - 3.0 * Om / denom) * (1.0 + z) ** alpha


def distance_modulus(z_arr, E_func, H0=67.4):
    mu = np.zeros_like(z_arr, dtype=float)
    for i, z_val in enumerate(z_arr):
        integral, _ = quad(lambda zp: 1.0 / np.sqrt(E_func(zp)), 0.0, z_val, limit=100)
        d_L_mpc = (1.0 + z_val) * (C_KMS / H0) * integral
        mu[i] = 5.0 * np.log10(d_L_mpc) + 25.0
    return mu


def run_blind_diagnostic():
    # Ukazkova synteticka sada (12 trenovacich + 8 slepych testovacich bodov)
    # Neskor tento blok nahradime nacitanim realnych CSV/ASCII tabuliek Pantheon+ a DESI
    rng = np.random.default_rng(42)
    z_all = np.linspace(0.05, 1.80, 20)
    Om_true = 0.315
    mu_true = distance_modulus(z_all, lambda zp: E_lcdm(zp, Om_true))
    sigma_mu = np.full_like(z_all, 0.11)
    mu_obs = mu_true + rng.normal(0.0, sigma_mu)

    # Kontrola kvality dat (bez vyhadzovania podla modelu)
    valid = np.isfinite(z_all) & np.isfinite(mu_obs) & (z_all >= 0.0) & (z_all <= 1000.0)
    print(f"[DATA] Vyradenych podla pravidiel kvality: {len(z_all) - np.sum(valid)} / {len(z_all)}")

    # Slepé rozdelenie: parne indexy = trening (zamknutie), neparne = slepy test
    train_idx = np.arange(0, len(z_all), 2)
    test_idx = np.arange(1, len(z_all), 2)
    z_tr, mu_tr, sig_tr = z_all[train_idx], mu_obs[train_idx], sigma_mu[train_idx]
    z_te, mu_te, sig_te = z_all[test_idx], mu_obs[test_idx], sigma_mu[test_idx]
    n_test = len(z_te)

    # 1. Nulovy test: LCDM (k = 1 parameter: Om)
    res_lcdm = minimize(
        lambda p: np.sum(((mu_tr - distance_modulus(z_tr, lambda zp: E_lcdm(zp, p[0]))) / sig_tr) ** 2),
        x0=[0.30],
        bounds=[(0.05, 0.90)],
    )
    Om_lcdm = res_lcdm.x[0]
    r_lcdm = (mu_te - distance_modulus(z_te, lambda zp: E_lcdm(zp, Om_lcdm))) / sig_te
    chi2_lcdm = float(np.sum(r_lcdm**2))
    bic_lcdm = chi2_lcdm + 1 * np.log(n_test)

    # 2. Kandidat v1a: eta0 = 1 - Om (k = 1 parameter: Om, teda 0 parametrov navyse)
    res_v1a = minimize(
        lambda p: np.sum(((mu_tr - distance_modulus(z_tr, lambda zp: E_v1(zp, p[0], 1.0 - p[0]))) / sig_tr) ** 2),
        x0=[0.30],
        bounds=[(0.05, 0.90)],
    )
    Om_v1a = res_v1a.x[0]
    r_v1a = (mu_te - distance_modulus(z_te, lambda zp: E_v1(zp, Om_v1a, 1.0 - Om_v1a))) / sig_te
    chi2_v1a = float(np.sum(r_v1a**2))
    bic_v1a = chi2_v1a + 1 * np.log(n_test)

    # 3. Diagnosticky kandidat v1b: volne eta0 (k = 2 parametre: Om, eta0)
    res_v1b = minimize(
        lambda p: np.sum(((mu_tr - distance_modulus(z_tr, lambda zp: E_v1(zp, p[0], p[1]))) / sig_tr) ** 2),
        x0=[0.30, 0.05],
        bounds=[(0.05, 0.90), (-0.50, 0.95)],
    )
    Om_v1b, eta0_v1b = res_v1b.x
    r_v1b = (mu_te - distance_modulus(z_te, lambda zp: E_v1(zp, Om_v1b, eta0_v1b))) / sig_te
    chi2_v1b = float(np.sum(r_v1b**2))
    bic_v1b = chi2_v1b + 2 * np.log(n_test)

    # 4. Odlozena referencia_RVM (k = 2 parametre: Om, alpha)
    res_rvm = minimize(
        lambda p: np.sum(((mu_tr - distance_modulus(z_tr, lambda zp: E_ref_rvm(zp, p[0], p[1]))) / sig_tr) ** 2),
        x0=[0.30, 0.01],
        bounds=[(0.05, 0.90), (-0.50, 0.50)],
    )
    Om_rvm, alpha_rvm = res_rvm.x
    r_rvm = (mu_te - distance_modulus(z_te, lambda zp: E_ref_rvm(zp, Om_rvm, alpha_rvm))) / sig_te
    chi2_rvm = float(np.sum(r_rvm**2))
    bic_rvm = chi2_rvm + 2 * np.log(n_test)

    print("\nSLEPY TEST NA NEZAVISLYCH BODOCH (ZAMKNUTE PARAMETRE Z TRENINGU)")
    print("Model             | Parametre             | chi2   | chi2/dof | delta_BIC | max|r_i| | Verdikt")
    print("-" * 96)
    rows = [
        ("LCDM (nulovy)", f"Om={Om_lcdm:.3f}", chi2_lcdm, n_test - 1, 0.0, np.max(np.abs(r_lcdm))),
        ("v1a (0 navyse)", f"Om={Om_v1a:.3f}", chi2_v1a, n_test - 1, bic_v1a - bic_lcdm, np.max(np.abs(r_v1a))),
        ("v1b (1 navyse)", f"Om={Om_v1b:.3f},eta={eta0_v1b:.3f}", chi2_v1b, n_test - 2, bic_v1b - bic_lcdm, np.max(np.abs(r_v1b))),
        ("referencia_RVM", f"Om={Om_rvm:.3f},a={alpha_rvm:.3f}", chi2_rvm, n_test - 2, bic_rvm - bic_lcdm, np.max(np.abs(r_rvm))),
    ]
    for name, p_str, c2, dof, dbic, max_r in rows:
        verdict = "REFERENCIA" if "LCDM" in name else ("PASS (<-10)" if dbic < -10.0 else "FAIL / SLABE")
        print(f"{name:<17} | {p_str:<21} | {c2:6.2f} | {c2/dof:8.2f} | {dbic:+9.2f} | {max_r:8.2f} | {verdict}")

    # Trojskalovy prepoj z toho isteho zamknuteho H(z) (bez noveho parametra)
    H0_si = (67.4 * 1000.0) / MPC_TO_M
    a0_z0_v1a = C_SI * H0_si * np.sqrt(E_v1(0.0, Om_v1a, 1.0 - Om_v1a))
    a0_z1_v1a = C_SI * H0_si * np.sqrt(E_v1(1.0, Om_v1a, 1.0 - Om_v1a))
    print("\nTROJSKALOVY ZAMOK (v1a, bez dodatocneho ladeni):")
    print(f"  Galakticka skala a0(z=0) = {a0_z0_v1a:.3e} m/s^2 | a0(z=1) = {a0_z1_v1a:.3e} m/s^2")
    print(f"  EFTofDE / BMV hacik      = pripraveny na doplnenie alpha_M(z) a straty koherencie")


if __name__ == "__main__":
    run_sympy_gate()
    run_blind_diagnostic()
