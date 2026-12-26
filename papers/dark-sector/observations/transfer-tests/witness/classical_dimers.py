"""Exact finite ensemble averages for a classical alternative to the four-mode witness.

Units are k*x for position and E_R*t/hbar for time. No third-party packages.
"""

import argparse
import cmath
import csv
from itertools import product
from math import cos, fsum, pi

CIRCLES = (0.0, 2 * pi / 3, 4 * pi / 3)
OFFSETS = ((2 * pi / 3, 0.0), (0.0, 2 * pi / 3))
VELOCITIES = ((4, 0), (-4, 0), (0, 4), (0, -4))
POPULATION = list(product(product(CIRCLES, repeat=2), OFFSETS, VELOCITIES))
TIMES = (0.0, pi / 16, pi / 8, pi / 4, 0.37)
DIAGONALS = ((1, 1), (1, -1), (-1, 1), (-1, -1))
HOLDOUT = (2, 2)


def amplitude(dimer, q, time):
    centre, offset, velocity = dimer
    shift = sum(qi * (xi + vi * time) for qi, xi, vi in zip(q, centre, velocity))
    separation = sum(qi * di for qi, di in zip(q, offset))
    # Positions are centre +/- offset/2.
    return cmath.exp(-1j * shift) * (2 * cos(separation / 2))


def finite_covariance(q, time, count):
    pairs = [(amplitude(dimer, q, time), amplitude(dimer, q, 0.0)) for dimer in POPULATION]
    values = []
    # Independent centres, orientations and booster velocities for every dimer.
    for record in product(pairs, repeat=count):
        wave_t = sum(t for t, _ in record)
        wave_0 = sum(z for _, z in record)
        values.append(wave_t * wave_0.conjugate())
    return complex(fsum(z.real for z in values), fsum(z.imag for z in values)) / len(values)


def run():
    rows = []
    for count, q, t in product((1, 2), (*DIAGONALS, HOLDOUT), TIMES):
        calculated = finite_covariance(q, t, count)
        if q == HOLDOUT:
            classical = count * cos(8 * t)
            quantum = count * (cos(4 * t) + cos(12 * t))
        else:
            classical = quantum = count * cos(4 * t)
        assert abs(calculated - classical) < 3e-14
        rows.append({
            "particles": 2 * count, "qx_over_k": q[0], "qy_over_k": q[1],
            "time_ER_over_hbar": t, "classical_ensemble_real": calculated.real,
            "classical_ensemble_imag": calculated.imag, "classical_formula": classical,
            "quantum_symmetrised_formula": quantum,
        })
    return rows


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--csv", help="Save every verification row.")
    args = parser.parse_args()
    results = run()
    if args.csv:
        with open(args.csv, "w", newline="") as target:
            writer = csv.DictWriter(target, fieldnames=results[0], lineterminator="\n")
            writer.writeheader()
            writer.writerows(results)
    error = max(abs(complex(x["classical_ensemble_real"], x["classical_ensemble_imag"])
                    - x["classical_formula"]) for x in results)
    print(f"{len(results)} rows, {len(POPULATION)} possibilities per dimer, "
          f"max finite-ensemble error {error:.3g}.")
    for row in results:
        if row["particles"] == 4 and row["time_ER_over_hbar"] == 0 and row["qx_over_k"] > 0:
            print(f"q=({row['qx_over_k']},{row['qy_over_k']}) k, N=4, "
                  f"classical S={row['classical_ensemble_real']:.3f}, "
                  f"quantum S={row['quantum_symmetrised_formula']:.3f}")
