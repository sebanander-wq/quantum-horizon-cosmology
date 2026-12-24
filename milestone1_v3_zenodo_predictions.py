import hashlib
from datetime import datetime, timezone
import numpy as np
from scipy.integrate import quad, solve_ivp

# ==============================================================================
# ZAMKNUTE PARAMETRE Z TRENINGOVEJ ERY (PANTHEON+ STAT+SYS, 0 VOLNYCH PARAM. NAVYSE)
# ==============================================================================
OM_LOCKED = 0.3176
OM_LCDM_REF = 0.3150
H0_PLANCK = 67.4
SIGMA8_REF = 0.811
C_SI = 299792458.0
MPC_TO_M = 3.085677581491367e22
RD_SCALE = 29.88  # c / (H0 * r_d) kalibrovane na sucasny BAO zvukovy horizont

def E_v3a(z, Om=OM_LOCKED):
    return Om * (1.0 + z) ** 3 + (1.0 - Om) * (1.0 + (Om / 3.0) * np.log1p(z))

def E_lcdm(z, Om=OM_LCDM_REF):
    return Om * (1.0 + z) ** 3 + (1.0 - Om)

def w_v3a(z, Om=OM_LOCKED):
    Ode = (1.0 - Om) * (1.0 + (Om / 3.0) * np.log1p(z))
    dOde_dz = (1.0 - Om) * (Om / 3.0) / (1.0 + z)
    return -1.0 + ((1.0 + z) / 3.0) * (dOde_dz / Ode)

def growth_solver(E_func, Om):
    N_ini = np.log(0.001)
    def rhs(N, y):
        a = np.exp(N)
        z = 1.0 / a - 1.0
        eps = 1e-6
        dEdz = (E_func(z + eps, Om) - E_func(z - eps, Om)) / (2.0 * eps)
        dlnE_dlna = -(1.0 + z) * dEdz / E_func(z, Om)
        Om_a = Om * (1.0 + z) ** 3 / E_func(z, Om)
        return [y[1], 1.5 * Om_a * y[0] - (2.0 + 0.5 * dlnE_dlna) * y[1]]

    sol = solve_ivp(rhs, (N_ini, 0.0), [np.exp(N_ini), np.exp(N_ini)], dense_output=True, rtol=1e-8, atol=1e-10)
    D0 = sol.sol(0.0)[0]
    def fs8(zv):
        D, dD = sol.sol(-np.log1p(zv))
        return (dD / D) * SIGMA8_REF * (D / D0)
    return fs8

def generate_zenodo_predictions():
    z_targets = [0.30, 0.50, 0.70, 0.90, 1.10, 1.30, 1.50, 1.80, 2.10, 2.40]
    fs8_v3a = growth_solver(E_v3a, OM_LOCKED)
    fs8_lcdm = growth_solver(E_lcdm, OM_LCDM_REF)
    H0_si = (H0_PLANCK * 1000.0) / MPC_TO_M

    utc_stamp = datetime.now(timezone.utc).strftime("%Y-%m-%d %H:%M:%S UTC")
    lines = []
    lines.append("# Pre-Registered Predictions: Quantum Horizon Model `v3a` vs. Standard LCDM")
    lines.append(f"- **Timestamp (UTC):** {utc_stamp}")
    lines.append(f"- **Locked Equation:** `E(z) = Om*(1+z)^3 + (1-Om)*[1 + (Om/3)*ln(1+z)]` (0 extra free parameters)")
    lines.append(f"- **Locked Matter Density (from Pantheon+ full cov):** `Om = {OM_LOCKED:.4f}`")
    lines.append(f"- **Predicted S8 (z=0):** `S8_v3a = {SIGMA8_REF * np.sqrt(OM_LOCKED / 0.30):.4f}` (vs. Planck LCDM `0.8310`)")
    lines.append(f"- **Target Future Catalogs:** Euclid DR1, DESI DR3, Vera C. Rubin (LSST), Nancy Grace Roman\n")
    lines.append("| z | w_v3a(z) | DM/rd (v3a) | DM/rd (LCDM) | DH/rd (v3a) | DH/rd (LCDM) | fs8 (v3a) | fs8 (LCDM) | a0(z) [1e-10 m/s^2] |")
    lines.append("| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |")

    for zv in z_targets:
        dm_3, _ = quad(lambda zp: 1.0 / np.sqrt(E_v3a(zp)), 0.0, zv, limit=100)
        dm_l, _ = quad(lambda zp: 1.0 / np.sqrt(E_lcdm(zp)), 0.0, zv, limit=100)
        dh_3 = 1.0 / np.sqrt(E_v3a(zv))
        dh_l = 1.0 / np.sqrt(E_lcdm(zv))
        a0_z = (C_SI * H0_si * np.sqrt(E_v3a(zv))) / (2.0 * np.pi) * 1e10

        row = (
            f"| {zv:4.2f} | {w_v3a(zv):8.4f} | {RD_SCALE * dm_3:11.4f} | {RD_SCALE * dm_l:12.4f} | "
            f"{RD_SCALE * dh_3:11.4f} | {RD_SCALE * dh_l:12.4f} | {fs8_v3a(zv):9.4f} | {fs8_lcdm(zv):10.4f} | {a0_z:19.4f} |"
        )
        lines.append(row)

    report = "\n".join(lines)
    table_hash = hashlib.sha256(report.encode("utf-8")).hexdigest()
    report += f"\n\n- **Prediction Table SHA-256:** `{table_hash}`\n"

    with open("ZENODO_PREDICTIONS_v3a.md", "w", encoding="utf-8") as f:
        f.write(report)

    print(report)
    print("Subor ZENODO_PREDICTIONS_v3a.md bol uspesne vygenerovany a uzamknuty.")

if __name__ == "__main__":
    generate_zenodo_predictions()
