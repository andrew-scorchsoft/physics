"""Compare both independent reports against the pre-registered P44 conjunction."""

import json
import math
from pathlib import Path


def read(name):
    return json.loads(Path(__file__).with_name(name + ".json").read_text())


def require(cond, detail):
    if not cond:
        raise ValueError(detail)


a, b = read("matrix"), read("series")
pairs = {"max_residual": "max_residual", "scaled_max_residual": "scaled_max",
         "eigenvector_error": "eigen_residual", "mixed_max_residual": "mixed_max",
         "zero_boost_max_residual": "zero_boost_max", "trace_distance": "trace_distance",
         "log_condition": "log_condition", "endpoint_leakage": "endpoint_leakage"}
cases = [(1, 1, 1, m, False) for m in (8, 12, 16)]
cases += [(1.4, 2, .65, m, True) for m in (15, 20)]
require(len(a) == len(b) == len(cases), "case count")
largest = 0
previous = {}
for x, y, case in zip(a, b, cases):
    for row, size in ((x, "grid_points"), (y, "grid_size")):
        require(tuple(row[k] for k in ("S", "E", "A", "m", "held_out")) == case, case)
        require(row["n"] == row["m"]**2 and row[size] == (114 if case[-1] else 85), case)
    for i, j in pairs.items():
        diff = abs(x[i]-y[j])
        require(diff <= (1e-7 if i == "log_condition" else 1e-8), (case, i, diff))
        largest = max(largest, diff)
    for name, row in (("matrix", x), ("series", {i: y[j] for i, j in pairs.items()})):
        require(.1 <= row["scaled_max_residual"] <= 1.5*math.pi+1e-8, case)
        require(row["eigenvector_error"] < 1e-9 and row["endpoint_leakage"] > .99, case)
        require(row["trace_distance"] <= math.exp(-16)+1e-12, case)
        require(row["mixed_max_residual"] > .7 and row["zero_boost_max_residual"] > 1, case)
        key = (name, case[:3])
        require(row["max_residual"] < previous.get(key, math.inf), case)
        previous[key] = row["max_residual"]
print(f"Passed all {len(cases)} cases. Largest absolute discrepancy {largest:.4g}.")
