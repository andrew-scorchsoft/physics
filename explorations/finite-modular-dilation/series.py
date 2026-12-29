"""D230 independent numerical check for finite modular motion and its sensitivity."""

import json
import os
from decimal import Decimal, localcontext
from pathlib import Path

for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
            "VECLIB_MAXIMUM_THREADS", "BLIS_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[key] = "1"

import numpy as np


def reference(S, m):
    # Decimal retains even the lowest weights in the partition sum and trace
    # distance. Only log differences enter the double-precision packet phase.
    with localcontext() as context:
        context.prec = 70
        pi = Decimal("3.141592653589793238462643383279502884197169399375105820974944592307816")
        unit = 2 * pi**2 / Decimal(str(S))
        raw = [-unit * m * i for i in range(m)] + [unit * j for j in range(m)]

        def logsumexp(values):
            top = max(values)
            return top + sum((x - top).exp() for x in values).ln()

        log_z = logsumexp(raw)
        logs = [x - log_z for x in raw]
        eps = Decimal(-16).exp()
        log_keep = (1 - eps).ln()
        log_floor = -16 - Decimal(2 * m).ln()
        mixed = [logsumexp([x + log_keep, log_floor]) for x in logs]
        distance = sum(abs(x.exp() - y.exp()) for x, y in zip(logs, mixed)) / 2

        def rates(weights):
            return np.array([float((x - y) / (2 * pi))
                             for x in weights[:m] for y in weights[m:]])

        return rates(logs), rates(mixed), float(max(logs) - min(logs)), float(distance)


def run(S, E, A, m, held_out):
    n = m * m
    t = np.arange(n) / n
    w = np.sqrt(2 / n) * np.sin(np.pi * t)
    x = 2 * S * t
    diagonal = E * np.exp(np.minimum(x, 2 * S - x))
    psi = np.fft.ifft(w, norm="ortho")

    def q(u):
        return u - psi * np.vdot(psi, u)

    def apply(u, shift=0.0):
        # Matrix-free action of P - shift I in position space.
        return ((E - shift) * psi * np.vdot(psi, u)
                + q((diagonal - shift) * q(u)))

    centre = E * (1 + np.exp(S)) / 2

    def evolve(v, a):
        # The centred operator times a has norm < 2 on both menus.
        # The degree-36 Taylor remainder is at most exp(2) 2^37 / 37!.
        total = term = v
        for order in range(1, 37):
            term = (1j * a / order) * apply(term, centre)
            total = total + term
        return np.exp(1j * a * centre) * total

    s_grid = [S * j / 16 for j in range(17)]
    a_grid = [A * j / 2 for j in range(-2, 3)]
    if held_out:
        s_grid.extend([S * np.sqrt(2) / 3, S * np.sqrt(3) / 2])
        a_grid.append(A / np.sqrt(3))

    def packet(s, rates):
        return np.fft.ifft(w * np.exp(1j * s * rates), norm="ortho")

    def maximum(rates):
        values = []
        for s in s_grid:
            v = packet(s, rates)
            for a in a_grid:
                target = np.exp(1j * a * E * np.exp(s)) * v
                values.append(np.linalg.norm(evolve(v, a) - target))
        return float(np.max(values))

    rates, mixed_rates, log_condition, distance = reference(S, m)
    peak = maximum(rates)
    return {
        "S": S, "E": E, "A": A, "m": m, "n": n, "held_out": held_out,
        "grid_size": len(s_grid) * len(a_grid),
        "max_residual": peak,
        "scaled_max": float(n * peak / (S * A * E * np.exp(S))),
        "eigen_residual": float(np.linalg.norm(apply(psi) - E * psi)),
        "endpoint_leakage": float(1 - abs(np.vdot(psi, packet(S, rates)))**2),
        "log_condition": log_condition,
        "mixed_max": maximum(mixed_rates),
        "trace_distance": distance,
        "zero_boost_max": maximum(np.zeros(n)),
    }


if __name__ == "__main__":
    cases = [(1, 1, 1, m, False) for m in (8, 12, 16)]
    cases += [(1.4, 2, 0.65, m, True) for m in (15, 20)]
    results = []
    for case in cases:
        try:
            row = run(*case)
            json.dumps(row, allow_nan=False)
            results.append(row)
        except Exception as error:
            results.append({"case": case, "error": repr(error)})
    Path(__file__).with_suffix(".json").write_text(
        json.dumps(results, indent=2, allow_nan=False) + "\n", encoding="utf-8"
    )
    if any("error" in r for r in results):
        raise SystemExit("Errors retained in series.json")
