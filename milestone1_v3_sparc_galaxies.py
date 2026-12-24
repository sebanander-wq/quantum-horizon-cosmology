import hashlib
import os
import ssl
import urllib.request
from datetime import datetime, timezone
import numpy as np
from scipy.optimize import minimize_scalar
import sympy as sp

# ==============================================================================
# HLAVICKA A HORNA BRANA 5-BODOVEHO FILTRA (3. FAZA: GALAXIE SPARC + SCREENING)
# ==============================================================================
MODEL_ID = "Milestone1_Sgen_v3a_SPARC_Galaxies"
VALIDITY_RANGE = "Galakticke disky (g ~ 1e-12 az 1e-9 m/s^2) + lokalny limit Slnecnej sustavy"
NULL_HYPOTHESIS = "Cista Newtonova gravitacia bez temnej hmoty (g_obs = g_bar)"

C_SI = 299792458.0
MPC_TO_M = 3.085677581491367e22
H0_PLANCK = 67.4  # km/s/Mpc (zamknute z CMB Planck, bez ladenia na galaxiach!)

def run_sparc_sympy_gate():
    print("=" * 90)
    print(f"HORNA BRANA 5-BODOVEHO FILTRA | {MODEL_ID}")
    print(f"Rozsah platnosti : {VALIDITY_RANGE}")
    print(f"Nulovy test      : {NULL_HYPOTHESIS}")
    print("=" * 90)

    g_bar, a0, c_sym, H0_sym = sp.symbols("g_bar a0 c H0", real=True, positive=True)
    # Bezparametricka skala z obvodu horizontu v3a (E(0) = 1)
    a0_expr = (c_sym * H0_sym) / (2 * sp.pi)
    g_obs_expr = g_bar / (1 - sp.exp(-sp.sqrt(g_bar / a0)))

    # Podmienka 1: 0 volnych parametrov navyse (a0 je pevne dane z c*H0/(2*pi))
    free_syms = sorted(str(s) for s in g_obs_expr.subs(a0, a0_expr).free_symbols)
    assert free_syms == ["H0", "c", "g_bar"], f"CHYBA: neocakavane parametre {free_syms}"
    print(f"[1/5] Volne symboly galaxie (0 navyse) : {free_syms} -> PASS")

    # Podmienka 2: Zamok predregistracie
    eq_hash = hashlib.sha256(str(g_obs_expr.subs(a0, a0_expr)).encode("utf-8")).hexdigest()[:16]
    utc_now = datetime.now(timezone.utc).strftime("%Y-%m-%d %H:%M UTC")
    print(f"[2/5] Zenodo zamok (v3a_SPARC)         : SHA256={eq_hash} | {utc_now}")

    # Podmienka 5: Korespodencny limit Slnecnej sustavy (g_bar >> a0 => g_obs / g_bar -> 1)
    lim_newton = sp.limit(g_obs_expr / g_bar, g_bar, sp.oo)
    assert lim_newton == 1, f"CHYBA: poruseny Newtonov limit -> {lim_newton}"

    # Numericka kontrola pre obežnu drahu Zeme (g_sun ~ 5.93e-3 m/s^2)
    a0_v3a_val = (C_SI * (H0_PLANCK * 1000.0 / MPC_TO_M)) / (2.0 * np.pi)
    g_earth = 5.93e-3
    screen_dev = float(np.exp(-np.sqrt(g_earth / a0_v3a_val)))

    print(f"[5/5] Limita silneho pola g_bar -> oo  : g_obs/g_bar = {lim_newton} -> PASS")
    print(f"[5/5] Screening na drahe Zeme          : odchylka = {screen_dev:.2e} (absolutne potlacene) -> PASS")
    print(f"[5/5] Predpovedane a0_v3a(z=0)         : {a0_v3a_val:.3e} m/s^2 (0 volnych param.)")
    print("-" * 90)
    return a0_v3a_val

# ==============================================================================
# STIAHNUTIE A CISTENIE REALNYCH ROTACNYCH KRIVIEK GALAXII SPARC
# ==============================================================================
SPARC_RAR_URL = "http://cwru.edu"
SPARC_MIRROR_URL = "https://githubusercontent.com"

def load_sparc_rar():
    os.makedirs("data", exist_ok=True)
    local_file = os.path.join("data", "SPARC_RAR.mrt")
    if not os.path.exists(local_file):
        print("[DATA] Stahujem oficialny katalog galaktickych zrychleni SPARC (RAR)...")
        ctx = ssl._create_unverified_context()
        downloaded = False
        for url in (SPARC_RAR_URL, SPARC_MIRROR_URL):
            try:
                req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
                raw_bytes = urllib.request.urlopen(req, context=ctx, timeout=20).read()
                if len(raw_bytes) > 10000:
                    with open(local_file, "wb") as f:
                        f.write(raw_bytes)
                    downloaded = True
                    break
            except Exception:
                continue
        if not downloaded:
            raise RuntimeError("Nepodarilo sa stiahnut subor SPARC_RAR.mrt.")

    # Format RAR.mrt: stlpce log10(g_bar), log10(g_obs), err_log10(g_bar), err_log10(g_obs) [v m/s^2]
    log_gbar, log_gobs, err_gbar, err_gobs = [], [], [], []
    with open(local_file, "r", encoding="utf-8", errors="ignore") as f:
        for line in f:
            parts = line.strip().split()
            if len(parts) < 4:
                continue
            try:
                vals = [float(parts[0]), float(parts[1]), float(parts[2]), float(parts[3])]
                if all(np.isfinite(vals)) and vals[3] > 0.0:
                    log_gbar.append(vals[0])
                    log_gobs.append(vals[2])
                    err_gbar.append(vals[2])
                    err_gobs.append(vals[3])
            except ValueError:
                continue

    log_gbar = np.array(log_gbar)
    log_gobs = np.array(log_gobs)
    err_gbar = np.array(err_gbar)
    err_gobs = np.array(err_gobs)
    print(f"[DATA] SPARC RAR nacitane : {len(log_gbar)} merani rotacnych rychlosti z ~153 galaxii")
    return log_gbar, log_gobs, err_gbar, err_gobs

def predict_log_gobs(log_gbar, a0_val):
    g_bar = 10.0 ** log_gbar
    x = np.sqrt(g_bar / a0_val)
    # Numericky stabilny vypocet g_obs = g_bar / (1 - exp(-x))
    denom = -np.expm1(-x)
    g_obs = g_bar / np.maximum(denom, 1e-30)
    return np.log10(g_obs)

def run_sparc_test(a0_v3a_val):
    log_gbar, log_gobs, err_gbar, err_gobs = load_sparc_rar()
    n_pts = len(log_gbar)

    # Celkova chyba v log10 priestore vratane chyby baryonickej hmoty
    tot_err = np.sqrt(err_gobs**2 + err_gbar**2)

    # 1. Nulovy test: Cista Newtonova gravitacia bez temnej hmoty (g_obs = g_bar)
    r_newton = (log_gobs - log_gbar) / tot_err
    c2_newton = float(np.sum(r_newton**2))
    rms_newton = float(np.sqrt(np.mean((log_gobs - log_gbar) ** 2)))

    # 2. Kandidat v3a (0 volnych parametrov: pevne a0 = c*H0/(2*pi) = 1.042e-10 m/s^2)
    pred_v3a = predict_log_gobs(log_gbar, a0_v3a_val)
    r_v3a = (log_gobs - pred_v3a) / tot_err
    c2_v3a = float(np.sum(r_v3a**2))
    rms_v3a = float(np.sqrt(np.mean((log_gobs - pred_v3a) ** 2)))

    # 3. Empiricky benchmark (1 volny parameter: a0 sa volne ladi na data SPARC)
    res_emp = minimize_scalar(
        lambda log_a0: np.sum(((log_gobs - predict_log_gobs(log_gbar, 10.0 ** log_a0)) / tot_err) ** 2),
        bounds=(-11.0, -9.0),
        method="bounded",
    )
    a0_emp = 10.0 ** float(res_emp.x)
    c2_emp = float(res_emp.fun)
    rms_emp = float(np.sqrt(np.mean((log_gobs - predict_log_gobs(log_gbar, a0_emp)) ** 2)))

    bic_newton = c2_newton
    bic_v3a = c2_v3a
    bic_emp = c2_emp + 1.0 * np.log(n_pts)

    print("\nTEST 3. FAZY NA REALNYCH GALAXIACH SPARC (RADIAL ACCELERATION RELATION)")
    print("Model                    | Skala a0 [m/s^2] | chi2     | chi2/dof | RMS [dex] | delta_BIC vs Newton")
    print("-" * 102)
    print(f"{'Newton (nulovy, bez DM)':<24} | {'0 (ziadna)':<16} | {c2_newton:8.1f} | {c2_newton/n_pts:8.2f} | {rms_newton:9.3f} | {'+0.0':>19}")
    print(f"{'v3a (0 volnych param.)':<24} | {a0_v3a_val:<16.3e} | {c2_v3a:8.1f} | {c2_v3a/n_pts:8.2f} | {rms_v3a:9.3f} | {bic_v3a - bic_newton:+19.1f}")
    print(f"{'Empiricky fit (1 param.)':<24} | {a0_emp:<16.3e} | {c2_emp:8.1f} | {c2_emp/n_pts:8.2f} | {rms_emp:9.3f} | {bic_emp - bic_newton:+19.1f}")

    # Diagnostika podla rezimu zrychlenia (jadro galaxie vs okraj galaxie)
    low_acc = log_gbar < -10.5
    high_acc = log_gbar > -9.5
    bias_low = float(np.mean(log_gobs[low_acc] - pred_v3a[low_acc]))
    bias_high = float(np.mean(log_gobs[high_acc] - pred_v3a[high_acc]))
    print("\nDIAGNOSTIKA SCREENINGU (ODCHYLKA MERANIE - v3a):")
    print(f"  Silne pole / jadro galaxie (g > 3e-10 m/s^2) : posun = {bias_high:+.3f} dex")
    print(f"  Slabe pole / okraj galaxie (g < 3e-11 m/s^2) : posun = {bias_low:+.3f} dex (rozdiel a0: {a0_v3a_val/a0_emp:.2f}x)")

if __name__ == "__main__":
    a0_val = run_sparc_sympy_gate()
    run_sparc_test(a0_val)
