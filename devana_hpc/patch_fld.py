"""Perturbacie pre v3a/v4a: skalarna tekutina s cs^2 = 1 (CLASS v3.4.5).
Pouzitie:  python patch_fld.py class_public      potom  pip install ./class_public
V CLASS nastav: Omega_Lambda=0, w0_fld=-0.99, wa_fld=0, cs2_fld=1, use_ppf=no
a premennu prostredia QH_FLD=v3a alebo v4a (volitelne QH_ETA=cislo)."""
import sys
from pathlib import Path

path = Path(sys.argv[1]) / "source/background.c"
src = path.read_text()
start = src.index("int background_w_fld(")
end = src.index("return _SUCCESS_;", start)
block = r'''/* quantum-horizon: v3a / v4a as a fluid with perturbations */
  {
    const char * qh = getenv("QH_FLD");
    if (qh != NULL) {
      const char * e = getenv("QH_ETA");
      double b = (e != NULL) ? atof(e) : (pba->Omega0_cdm + pba->Omega0_b) / 3.0;
      double aa = (a > 1e-10) ? a : 1e-10;   /* CLASS calls this also at a = 0 */
      if (strcmp(qh, "v3a") == 0) {
        double f = 1. - b * log(aa);
        *w_fld = -1. + b / (3. * f);
        *dw_over_da_fld = b * b / (3. * aa * f * f);
        *integral_fld = log(f);
      }
      else if (strcmp(qh, "v4a") == 0) {
        double f = 1. + b * (1. - aa);
        *w_fld = -1. + b * aa / (3. * f);
        *dw_over_da_fld = b * (1. + b) / (3. * f * f);
        *integral_fld = log(f);
      }
      else {
        class_stop(pba->error_message, "unknown QH_FLD '%s'", qh);
      }
    }
  }

  '''
src = src[:end] + block + src[end:]
src = src.replace('#include "background.h"', '#include "background.h"\n#include <stdlib.h>\n#include <string.h>', 1)
path.write_text(src)
print("background_w_fld patched")
