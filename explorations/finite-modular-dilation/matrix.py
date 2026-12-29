"""D230. Test finite modular dilation on the prescribed synthetic packets."""

import json
import os
from decimal import Decimal, localcontext
from math import exp, pi, sqrt
from pathlib import Path

for variable in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS",
                 "BLIS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[variable] = "1"

import numpy as np


def logsumexp(values):
    top = max(values)
    return top + sum((v - top).exp() for v in values).ln()


def reference(S, m):
    # Decimal has enough exponent range for even the smallest populations.
    # Only log weights enter the complex double precision calculation.
    with localcontext() as context:
        context.prec = 60
        scale = 2 * Decimal("3.14159265358979323846264338327950288419716939937510582097494")**2 / Decimal(str(S))
        logs = [-scale * m * i for i in range(m)] + [scale * j for j in range(m)]
        normaliser = logsumexp(logs)
        original = [v - normaliser for v in logs]
        epsilon = Decimal(-16).exp()
        keep = (1 - epsilon).ln()
        floor = Decimal(-16) - Decimal(2*m).ln()
        mixed = [logsumexp((v + keep, floor)) for v in original]
        distance = sum(abs(u.exp() - v.exp()) for u, v in zip(original, mixed)) / 2
        return (np.array(original, dtype=float), np.array(mixed, dtype=float),
                float(distance), float(max(logs) - min(logs)))


def evaluate(S, E, A, m, held_out):
    n = m*m
    k = np.arange(n)
    s = S * np.array([i / 16 for i in range(17)]
                     + ([sqrt(2)/3, sqrt(3)/2] if held_out else []))
    a = A * np.array([-1, -0.5, 0, 0.5, 1] + ([1/sqrt(3)] if held_out else []))
    original, mixed, distance, log_condition = reference(S, m)

    # Reduce integer products modulo n before taking the Fourier phases.
    transform = np.exp(2j * pi * (np.outer(k, k) % n) / n) / sqrt(n)
    w = sqrt(2/n) * np.sin(pi*k/n)
    psi = transform @ w
    x = 2*S*k/n
    D = E * np.exp(np.minimum(x, 2*S - x))
    projector = np.outer(psi, psi.conj())
    Q = np.eye(n) - projector
    P = E*projector + (Q * D) @ Q
    eigenvalues, U = np.linalg.eigh(P)

    def packets(logs):
        differences = logs[k // m] - logs[m + k % m]
        phases = np.exp(1j * np.outer(differences, s) / (2*pi))
        return transform @ (w[:, None] * phases)

    def maximum(v):
        # Each column is one s. Apply the full unitary for every a.
        coefficients = U.conj().T @ v
        norms = []
        for t in a:
            evolved = U @ (np.exp(1j * t * eigenvalues)[:, None] * coefficients)
            target = np.exp(1j * t * E * np.exp(s)) * v
            norms.append(np.linalg.norm(evolved - target, axis=0))
        return float(np.max(norms))

    v = packets(original)
    residual = maximum(v)
    return {
        "S": S, "E": E, "A": A, "m": m, "n": n, "held_out": held_out,
        "grid_points": len(s) * len(a),
        "max_residual": residual,
        "scaled_max_residual": n*residual / (S*A*E*exp(S)),
        "eigenvector_error": float(np.linalg.norm(P @ psi - E*psi)),
        "endpoint_leakage": float(1 - abs(np.vdot(psi, v[:, 16]))**2),
        "log_condition": log_condition,
        "mixed_max_residual": maximum(packets(mixed)),
        "trace_distance": distance,
        "zero_boost_max_residual": maximum(np.broadcast_to(psi[:, None], v.shape)),
    }


if __name__ == "__main__":
    results = [evaluate(1, 1, 1, m, False) for m in (8, 12, 16)]
    results.extend(evaluate(1.4, 2, 0.65, m, True) for m in (15, 20))
    Path(__file__).with_suffix(".json").write_text(
        json.dumps(results, indent=2, allow_nan=False) + "\n", encoding="utf-8"
    )
