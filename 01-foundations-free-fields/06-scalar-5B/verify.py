"""Read-only checks of archived or freshly generated tables."""
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from _checks import require, residual, results, table

root = results(__file__, 13)
symbolic = table(root, "symbolic", 10)
require(all(r["equivalent_char"] == "True" and
            (r["q_local"] == "True") == bool(r["q_expected"]) and
            (r["all_local"] == "True") == bool(r["all_expected"]) for r in symbolic),
        "Hankel and full canonical criteria")
modes = table(root, "modes", 640)
require(min(min(r["min_H"], r["min_abs_E"]) for r in modes) > 0, "positive mode energies")
residual(modes, "purity CCR V_stationary modes F_similar qq_rebuilt eig_original", 1e-9)
flux = table(root, "fixed_flux", 160)
residual(flux, "flux_error", 5e-14)
residual(flux, "high_k_error", 1e-8)
slopes = table(root, "mixed_slopes", 129)
last = max(slopes, key=lambda r: r["radius"])
require(abs(last["slow"] - 1) < 1e-8 and abs(last["fast"] - 3**0.5) < 1e-8,
        "two distinct UV speeds")
detectors = table(root, "detector", 36)
outside = [r for r in detectors if r["d"] > 0.3 + 3**0.5]
residual(outside, "mixed11 mixed21", 1e-10)
require(min(r["shear_qp11"] for r in outside) > 1e-7 and
        max(r["mixed21"] for r in detectors if 1.3 < r["d"] < 2) > 1e-4,
        "exterior shear and fast mixed response")
radial = table(root, "radial", 48)
errors = [max(abs(r["fd" + c] - r["fourier" + c]) for r in radial
              if r["dx"] == dx for c in ("11", "21"))
          for dx in sorted({r["dx"] for r in radial}, reverse=True)]
require(len(errors) == 4 and errors[-1] < 1e-7 and
        all(a > 6*b for a, b in zip(errors, errors[1:])), "radial PDE refinement")
