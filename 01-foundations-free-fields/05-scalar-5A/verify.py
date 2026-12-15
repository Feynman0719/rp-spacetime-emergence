"""Read-only checks of archived or freshly generated tables."""
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from _checks import require, residual, results, table

root = results(__file__, 15)
moments = table(root, "moments", 9)
require(all(r["recurrence_zero"] == r["determinant_zero"] == 1 for r in moments),
        "moment recursion and determinant residuals vanish")
locality = {r["model"]: r for r in table(root, "locality", 7)}
require(locality["shear_8"]["full_polynomial"] == 1 and
        locality["phi_only"]["KG"] == 1 and locality["phi_only"]["full_polynomial"] == 0,
        "local field with nonlocal canonical partner")
modes = table(root, "dynamics", 9)
residual(modes, "purity CCR covariance commutator", 1e-10)
require(min(min(r["H_min"], r["E_min"]) for r in modes) > 0, "positive energy")
residual(table(root, "directions", 100), "abs_diff", 1e-8)
drifts = table(root, "stability", 12)
for row in drifts:
    expected = (1 + row["r"] ** 2) ** 0.5 - row["velocity"] * row["r"]
    if abs(expected - row["E_backward"]) > 1e-10:
        raise ValueError(row)
require(min(r["E_backward"] for r in drifts if r["velocity"] <= 1) > 0
        and min(r["E_backward"] for r in drifts) < 0, "supercritical drift changes sign")
profile = table(root, "exterior_profile", 100)
residual(profile, "phi_phi", 1e-11)
require(max(abs(r["pi_pi"] - r["exact_pi_pi"]) for r in profile) < 1e-11
        and min(r["pi_pi"] for r in profile) < -1e-4, "nonzero exterior momentum tail")
