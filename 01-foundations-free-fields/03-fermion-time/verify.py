"""Read-only checks of archived or freshly generated tables."""
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from _checks import require, residual, results, table

root = results(__file__, 22)
for name, count in (("exact_rank", 4), ("pair_rank", 5)):
    rows = table(root, name, count)
    require(all(r["unknowns"] - r["rank"] == r["nullity"] == r["predicted"] for r in rows),
            f"{name} nullities")
require(all(r["rank"] == r["unknowns"] for r in table(root, "unequal", 2)),
        "no unequal mass cross block")
modes = table(root, "random", 48)
residual(modes, "commutator projector hermiticity unitary", 1e-10)
require(sum(r["points"] for r in modes) == 1032 and min(r["margin"] for r in modes) >= 0.62,
        "sampled gap bound")
controls = table(root, "controls", 280)
for case, target in (("tilt_stable", 0.05), ("tilt_unstable", -0.2)):
    gap = min(r["hole_min"] for r in controls if r["name"] == case)
    require(abs(gap - target) < 1e-12, f"{case} hole minimum {gap:g}")
require(min(r["absE_minus_r"] for r in controls if r["name"] == "chemical") < -0.2,
        "chemical shift violates forward spectrum")
residual(table(root, "euclidean", 18), "equal_time_err transfer_err reconstruction_err", 1e-10)
front = table(root, "front", 90)
require(max(abs(r["real"] - r["fourier"]) for r in front) < 1e-10,
        "independent compact detector")
