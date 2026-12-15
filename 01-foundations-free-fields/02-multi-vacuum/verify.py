"""Read-only checks of archived or freshly generated tables."""
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from _checks import require, residual, results, table

root = results(__file__, 16)
rings = table(root, "rings", 21)
require(min(r["min_hessian"] for r in rings) > 0, "positive quadratic forms")
residual(rings, "cov_error purity_error stationary_error energy_error flow_error", 2e-10)
speed = {r["case"]: r for r in table(root, "speeds", 7)}
require(speed["noncommuting"]["comm_AU"] > 0.04 and speed["coupled"]["comm_AR"] > 0.11
        and speed["coupled"]["margin_k8"] < 0 < speed["KG"]["margin_k8"],
        "noncommuting controls and forward spectrum")
front = table(root, "front", 24)
components = ("11", "12", "21", "22")
error = max(abs(r["real" + c] - r["fourier" + c]) for c in components for r in front)
outside = max(abs(r["fourier" + c]) for c in components for r in front if r["s"] > 1)
require(max(error, outside) < 1e-10, "real/Fourier agreement and exterior support")
for case in ("coupled", "split"):
    layer = [r["fourier22"] for r in front if r["case"] == case and 0.6 < r["s"] < 1]
    require(bool(layer) and (max(layer) < -1e-7 if case == "coupled"
                             else max(map(abs, layer)) < 1e-10), f"{case} slow field at outer layer")
flips = table(root, "flips", 4)
residual(flips, "delta1 delta2", 1e-12)
require(all((r["delta3"] > 0.1) == (r["case"] != "diagonal") for r in flips),
        "third moment detects sheet mixing")
