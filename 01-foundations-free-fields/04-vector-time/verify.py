"""Read-only checks of archived or freshly generated tables."""
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from _checks import require, residual, results, table

root = results(__file__, 20)
rank = table(root, "rank", 6)
require(all(r["unknowns"] - r["rank"] == r["nullity"] == r["predicted"] for r in rank),
        "Maxwell and Proca dimensions")
proca = table(root, "proca_random", 34)
residual(proca, "C3 commute normal_modes propagation covariance CCR energy physical_cov", 1e-10)
require(min(r["min_E_over_w"] for r in proca) > 0.199999, "Proca stability bound")
branches = table(root, "branches", 3)
require(max(abs(r["observed_min"] - r["exact_min"]) for r in branches) < 1e-12
        and min(r["exact_min"] for r in branches) > 0
        and sum(r["E_at_8"] < 8 for r in branches) == 2, "stable gaps, two forward violations")
photons = table(root, "maxwell", 120)
residual(photons, "C2 transversality covariance CCR standard_kernel helicity_spectrum", 1e-11)
require(min(r["pos_min"] for r in photons) > 0.49 and
        min(r["dual_Q_min_over_r"] for r in photons) < -0.15, "duality shift loses positivity")
tails = table(root, "tails", 6)
require(all(abs(r["Maxwell_standard_iKxx"]) < 1e-9 and r["Maxwell_p"] > 0.01
            and abs(r["Maxwell_exact_ImKxy"] - r["Maxwell_p"]) < 1e-9
            and abs(r["Proca_exact_limit"] - r["Proca_p_limit"]) < 1e-10 for r in tails),
        "exterior tails against analytic controls")
