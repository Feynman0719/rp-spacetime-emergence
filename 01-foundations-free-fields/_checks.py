"""Shared read-only helpers for the six free-field experiments."""
import argparse
import csv
import json
import math
from pathlib import Path


def require(condition, message):
    if not condition:
        raise AssertionError(message)
    print("PASS", message)


def results(script, expected_checks):
    parser = argparse.ArgumentParser(description="Audit the archive or a new experiment directory.")
    parser.add_argument("directory", nargs="?", type=Path,
                        default=Path(script).resolve().parent / "results")
    root = parser.parse_args().directory
    summary = json.loads((root / "summary.json").read_text(encoding="utf-8"))
    checks = summary["checks"]
    require(len(checks) == expected_checks and all(v is True for v in checks.values()),
            f"experiment recorded {expected_checks} successful checks")
    return root


def table(root, name, count):
    with (root / (name + ".csv")).open(encoding="utf-8", newline="") as stream:
        rows = list(csv.DictReader(stream))
    if len(rows) != count:
        raise ValueError(f"{name}: expected {count} rows, got {len(rows)}")
    for row in rows:
        for key, value in row.items():
            try:
                number = float(value)
            except ValueError:
                continue
            if not math.isfinite(number):
                raise ValueError(f"{name}: nonfinite {key}")
            row[key] = number
    return rows


def residual(rows, columns, tolerance):
    error = max(abs(row[k]) for row in rows for k in columns.split())
    require(error < tolerance, f"{columns} max |error| = {error:.4g} < {tolerance:g}")
