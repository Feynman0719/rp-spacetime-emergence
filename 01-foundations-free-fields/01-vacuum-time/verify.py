"""Read-only checks of archived or freshly generated tables."""
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from _checks import require, residual, results, table

root = results(__file__, 17)
vacuum = table(root, "vacuum", 18)
require(min(r["min_G"] for r in vacuum) > 0 and
        min(r["min_symplectic_eigenvalue"] for r in vacuum) >= 0.5 - 1e-9,
        "positive Hessians and uncertainty bound")
residual(vacuum, "spectrum_error covariance_error purity_error stationarity_error flow_error", 1e-9)
for size in {r["N"] for r in vacuum}:
    entropy = [r["entropy_nats"] for r in vacuum if r["N"] == size]
    require(len(entropy) == 6 and max(entropy) - min(entropy) < 1e-8,
            f"N={size:g}: same half-ring entropy")
boost = [r for r in table(root, "boost", 24) if r["intervals"] == 2048]
require(len(boost) == 6 and [r["case"] for r in boost
        if max(abs(r["fixed_B_P"]), abs(r["fixed_B_H"])) < 1e-8] == ["KG"],
        "only KG passes both fixed-boost tests")
outer = {r["case"]: r for r in table(root, "integrals", 18) if r["center"] == 2.5}
require(max(abs(r["box_large"] - r["integral"]) for r in outer.values()) < 1e-6
        and abs(outer["KG"]["integral"]) < 1e-8
        and min(outer[c]["integral"] for c in ("mass", "shift")) > 0.01,
        "exterior signals and independent quadrature")
