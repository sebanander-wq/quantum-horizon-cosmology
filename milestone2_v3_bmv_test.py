import hashlib
from datetime import datetime, timezone
import numpy as np
import sympy as sp

# ==============================================================================
# MILNIK 2 (4. FAZA EFEKTIVNEJ KV. GRAVITACIE): LABORATÓRNE TESTY SUPERPOZÍCIE BMV
# ==============================================================================
MODEL_ID = "Milestone2_Sgen_v3a_BMV_Decoherence_Bound"
VALIDITY_RANGE = "Kryogenne interferometre: m ~ 1e-16 az 1e-12 kg, d ~ 10 az 500 um, rho << rho_Planck"
NULL_HYPOTHESIS = "Cista unitarna kvantova gravitacia bez entropie horizontu (Gamma_grav = 0, V = 1.000)"

# Fyzikalne konstanty (SI) a zamknute Om z Pantheon+ (v3a)
G_SI = 6.67430e-11
HBAR_SI = 1.054571817e-34
C_SI = 299792458.0
MPC_TO_M = 3.085677581491367e22
H0_PLANCK = 67.4
OM_LOCKED = 0.3176

def run_bmv_sympy_gate():
    print("=" * 92)
    print(f"HORNA BRANA 5-BODOVEHO FILTRA | {MODEL_ID}")
    print(f"Rozsah platnosti : {VALIDITY_RANGE}")
    print(f"Nulovy test      : {NULL_HYPOTHESIS}")
    print("=" * 92)

    G, hbar, m, d, tau, Om, a0 = sp.symbols("G hbar m d tau Om a0", real=True, positive=True)
    # Bezparametricka entropicka väzba z Milnika 1 (eta_0 = Om / 3)
    eta0 = Om / 3
    g_loc = G * m / d**2
    phi_qm = G * m**2 * tau / (hbar * d)
    gamma_grav = eta0 * (G * m**2 / (hbar * d)) / (1 + a0 / g_loc)

    # Podmienka 1: 0 volnych parametrov navyse
    free_syms = sorted(str(s) for s in gamma_grav.free_symbols)
    assert free_syms == ["G", "Om", "a0", "d", "hbar", "m"], f"CHYBA: {free_syms}"
    print(f"[1/5] Volne symboly BMV (0 navyse)    : {free_syms} -> PASS")

    # Podmienka 2: SHA-256 zamok rovnice
    eq_hash = hashlib.sha256(str(gamma_grav).encode("utf-8")).hexdigest()[:16]
    utc_now = datetime.now(timezone.utc).strftime("%Y-%m-%d %H:%M UTC")
    print(f"[2/5] Zenodo zamok (v3a_BMV)          : SHA256={eq_hash} | {utc_now}")

    # Podmienka 5: Limity m -> 0, d -> oo a korespodencny princip Om -> 0
    lim_m0 = sp.limit(gamma_grav, m, 0)
    lim_doo = sp.limit(gamma_grav, d, sp.oo)
    lim_corr = sp.limit(gamma_grav, Om, 0)
    assert lim_m0 == 0 and lim_doo == 0 and lim_corr == 0

    # Rozmerova kontrola: [Gamma_grav * tau] musi byt bezrozmerne (rovnako ako phi_qm)
    ratio_high_g = sp.simplify(sp.limit(gamma_grav * tau / phi_qm, a0, 0))
    assert ratio_high_g == Om / 3

    print(f"[5/5] Limity m->0, d->oo, Om->0       : Gamma_grav = 0 -> PASS")
    print(f"[5/5] Bezrozmerny pomer dekoherencie  : Gamma*tau / phi_QM = Om/3 = {float(Om.subs(Om, OM_LOCKED)/3):.4f} -> PASS")
    print("-" * 92)

def generate_bmv_predictions():
    a0_0 = (C_SI * (H0_PLANCK * 1000.0 / MPC_TO_M)) / (2.0 * np.pi)
    eta0 = OM_LOCKED / 3.0

    # Experimentálne rezimy pre pripravovane kryogenne interferometre (BMV)
    configs = [
        ("Nanokrystal diamant (lahky)",   1.0e-15, 50.0e-6),
        ("Nanokrystal diamant (stredny)", 1.0e-14, 100.0e-6),
        ("Standardny BMV ciel (1e-14 kg)", 1.0e-14, 200.0e-6),
        ("Tazky kryogenny rezonator",     1.0e-13, 200.0e-6),
    ]

    lines = []
    lines.append("# Pre-Registered Predictions: Milestone 2 — Quantum Superposition (BMV Tests)")
    lines.append(f"- **Timestamp (UTC):** {datetime.now(timezone.utc).strftime('%Y-%m-%d %H:%M:%S UTC')}")
    lines.append(f"- **Coupling Constant (locked from Milestone 1 `v3a`):** `eta_0 = Om / 3 = {eta0:.5f}` (0 extra free parameters)")
    lines.append("- **Entanglement Phase Target:** `Delta_phi_QM = G * m^2 * tau / (hbar * d) = 1.0 rad`\n")
    lines.append("| Experimental Regime | Mass m [kg] | Sep. d [um] | Entangle Time tau [s] | Gamma_grav [1/s] | Visibility V_v3a | Visibility V_QM |")
    lines.append("| :--- | :---: | :---: | :---: | :---: | :---: | :---: |")

    for label, m_val, d_val in configs:
        tau_ent = (HBAR_SI * d_val) / (G_SI * m_val**2)
        g_loc = G_SI * m_val / (d_val**2)
        gamma = eta0 * (G_SI * m_val**2 / (HBAR_SI * d_val)) / (1.0 + a0_0 / g_loc)
        vis_v3a = np.exp(-gamma * tau_ent)
        lines.append(
            f"| {label:<29} | {m_val:11.1e} | {d_val*1e6:11.1f} | {tau_ent:21.3f} | {gamma:16.4e} | {vis_v3a:16.4f} | {'1.0000':>15} |"
        )

    report = "\n".join(lines)
    rep_hash = hashlib.sha256(report.encode("utf-8")).hexdigest()
    report += f"\n\n- **BMV Prediction Table SHA-256:** `{rep_hash}`\n"

    with open("ZENODO_PREDICTIONS_v3a_BMV.md", "w", encoding="utf-8") as f:
        f.write(report)

    print(report)
    print("Subor ZENODO_PREDICTIONS_v3a_BMV.md bol uspesne vygenerovany.")

if __name__ == "__main__":
    run_bmv_sympy_gate()
    generate_bmv_predictions()
