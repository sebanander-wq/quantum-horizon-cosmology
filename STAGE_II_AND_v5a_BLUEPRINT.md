# Náčrt budúcich smerov: Bonusová vetva v5a (I. etapa) a rovnice pre II. etapu
**Autor:** Sebastián Anderko (Independent Researcher, Slovakia)  
**Dátum:** 27. december 2026 (pracovná poznámka mimo hlavného rukopisu)

---

## 1. Bonusová bezparametrová vetva v5a (I. etapa — zložitejší prechod pre DESI DR3 a Euclid)
Ak dáta DESI DR3 a Euclid ukážu ostrejší obrat v neskorom vesmíre (zdanlivé prekročenie $w_{\text{eff}} < -1$ pri $z \sim 0.5 - 1$ bez fantómových duchov), dá sa s rovnakým geometrickým koeficientom $\eta_0 = \Omega_{m0}/3$ otestovať doplnková funkcia:

$$E^2_{\text{v5a}}(z) = \Omega_{m0}(1+z)^3 + \Omega_{r0}(1+z)^4 + (1 - \Omega_{m0} - \Omega_{r0}) \left[ 1 + \frac{\Omega_{m0}}{3} \left( \frac{z}{1+z} - \frac{z}{(1+z)^2} \right) \right]$$

---

## 2. Tri originálne kandidátske rovnice pre II. etapu (2028 – 2031)

### A. Ak kozmológia skončí na konštantnej $\Lambda\text{CDM}$ ($K = 0$): Prepojenie čiernej diery s kozmickým horizontom
$$f_{\text{QH}}(r) = 1 - \frac{r_s}{r} + \frac{\ell_{\text{Pl}}^2}{r^2} \ln\!\left(\frac{R_H}{r}\right)$$
*Testovanie:* Okolo $r \sim R_H$ dáva čistý $\Lambda\text{CDM}$ ($K = 0$), pri horizonte čiernej diery ($r \to r_s$) predpovedá posun pre **LISA** a **Einstein Telescope**.

### B. Ak DESI DR3 ukáže prechod cez $w = -1$: Bezparametrová väzba medzi horizontom a temnou hmotou

$$
\dot{\rho}_{\mathrm{DE}} + 3H\bigl(1 + w_{\mathrm{v4a}}(z)\bigr)\rho_{\mathrm{DE}} = -\frac{\Omega_{m0}}{3}\, H \rho_c (1+z)^{-2}
$$

*Testovanie:* Samotné pole ostáva bezduchové ($w_{\mathrm{v4a}} \ge -1$), prenos energie z temnej hmoty vytvára zdanlivé $w_{\mathrm{eff}} < -1$. 

### C. Ak platí konštantná $\Lambda\text{CDM}$ ($K = 0$): Holografický profil hustoty haló temnej hmoty
$$\rho_{\text{DM}}(r) = \frac{a_0}{4\pi G\, r} \left(1 + \frac{r}{r_s}\right)^{-2} \exp\!\left(-\frac{r}{R_H}\right), \qquad a_0(z) = \frac{c H(z)}{2\pi}$$
*Testovanie:* Slabé gravitačné šošovkovanie okolo izolovaných galaxií v katalógoch **Vera C. Rubin (LSST)** a **Euclid** bez narušenia Einsteinovej gravitácie v Slnečnej sústave (Cassini).

### D. Ak Hubbleovo napätie ($H_0$) prežije dáta JWST a Euclid nad $5\sigma$: Fázový prechod na horizonte pred rekombináciou
$$\Delta \rho_{EH}(z) = \alpha_{EH}\,\rho_{rad}(z_{eq})\left(\frac{1+z}{1+z_{eq}}\right)^3 \exp\!\left[-\left(\ln\frac{1+z}{1+z_{eq}}\right)^2\right] \implies \text{skrátenie } r_d \text{ a rast } H_0 \to 72\,\text{km/s/Mpc}$$
*Testovanie:* Aktivuje sa až v II. etape (2028 – 2030) cez `CLASS` s poruchami, iba ak nezávislé merania *JWST* a *Vera C. Rubin* potvrdia lokálne $H_0 \approx 73\,\text{km/s/Mpc}$ bez systematických chýb.
