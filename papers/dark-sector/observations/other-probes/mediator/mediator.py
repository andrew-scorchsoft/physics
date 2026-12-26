"""Source/mediator countermodels and two idealised Newtonian phase estimates."""

import json
from itertools import product
from math import atanh, pi, sin
from pathlib import Path

import numpy as np

G = 6.67430e-11
HBAR = 1.0545718176461565e-34
M_RB87 = 86.909180531 * 1.66053906892e-27
C_LIGHT = 299792458


def projector(v):
    return np.outer(v, v.conj())


def partial_trace_source(probe_source):
    """Trace out final two qubits in the ordering A,B,S_A,S_B."""
    return np.trace(probe_source.reshape(4, 4, 4, 4), axis1=1, axis2=3)


def negativity(rho):
    transposed = rho.reshape(2, 2, 2, 2).transpose(0, 3, 2, 1).reshape(4, 4)
    return float(-np.minimum(np.linalg.eigvalsh(transposed), 0).sum())


def countermodels():
    # Exact eight-level Weyl pair. A full commutator loop is a scalar on the
    # bus for every pair of probe basis states, independent of its temperature.
    dim = 8
    z = np.diag(np.exp(2j * pi * np.arange(dim) / dim))
    x = np.roll(np.eye(dim, dtype=complex), 1, axis=0)
    vec = []
    error = 0.0
    for a, b in product((1, -1), repeat=2):
        za, xb = np.linalg.matrix_power(z, a), np.linalg.matrix_power(x, b)
        loop = xb @ za @ xb.conj().T @ za.conj().T
        phase = np.exp(-1j * pi * a * b / 4)
        error = max(error, float(np.max(abs(loop - phase * np.eye(dim)))))
        vec.append(phase / 2)
    bus_target = np.array(vec)
    bus_state = projector(bus_target)

    # Local SWAPs exchange A with S_A and B with S_B.
    probe_plus = np.ones(4) / 2
    before = np.kron(probe_plus, bus_target).reshape(2, 2, 2, 2)
    after = before.transpose(2, 3, 0, 1).reshape(16)
    transfer = partial_trace_source(projector(after))
    equality = float(np.max(abs(transfer - bus_state)))

    # Each local source bit controls Z on its probe; trace the source afterwards.
    bell = np.array([1, 0, 0, 1]) / np.sqrt(2)
    dephased = np.diag(abs(bell)**2)
    phases = np.array([(-1)**(a*s + b*t)
                       for a, b, s, t in product((0, 1), repeat=4)])
    def probe_output(src):
        pair = np.kron(projector(probe_plus), src)
        return partial_trace_source(phases[:, None] * pair * phases[None, :])

    observed = probe_output(projector(bell))
    dephasing_error = float(np.max(abs(observed - probe_output(dephased))))
    assert error < 1e-14 and equality < 1e-14 and dephasing_error < 1e-14
    assert abs(negativity(transfer) - 0.5) < 1e-14 and negativity(observed) < 1e-14
    return {
        "max_bus_identity_error": error, "max_two_histories_state_difference": equality,
        "entangled_probe_negativity": negativity(transfer),
        "one_phase_only_probe_negativity_for_bell_source": negativity(observed),
        "phase_only_probe_change_after_source_dephasing": dephasing_error,
    }


def gravity_estimates():
    # Fig. 1 typical geometry of Asenbaum et al. Approximate two matched
    # triangular path splittings, fixed centre spacing, and one atom per probe.
    baseline, split, time_to_mirror = 0.20, 0.12, 0.70
    strength = G * M_RB87**2 / HBAR
    phase = 4 * time_to_mirror * strength * (atanh(split / baseline) / split - 1 / baseline)

    # Independent Gaussian quadrature of the rationalised four-path integrand.
    nodes, weights = np.polynomial.legendre.leggauss(40)
    separations = (nodes + 1) * split / 2
    integrand = 2 * separations**2 / (baseline * (baseline**2 - separations**2))
    check = time_to_mirror * strength * np.dot(integrand, weights)
    assert abs(check / phase - 1) < 1e-13

    # Bose et al. proposed hold-only geometry. Omit splitting/recombination.
    mass, centre, delta, hold = 1e-14, 450e-6, 250e-6, 2.5
    meso_phase = G * mass**2 * hold / HBAR * 2 * delta**2 / (centre * (centre**2 - delta**2))
    return {
        "rb87_triangular_pair": {
            "mass_kg": M_RB87, "nominal_centre_spacing_m": baseline, "maximum_arm_separation_m": split,
            "half_interrogation_s": time_to_mirror, "absolute_nonlocal_phase_rad": phase,
            "concurrence_for_initial_plus_plus": abs(sin(phase / 2)),
            "closest_branch_light_crossing_s": (baseline - split) / C_LIGHT,
            "numerical_integral_relative_error": float(abs(check / phase - 1)),
        },
        "bose_proposal_static_hold": {
            "mass_kg": mass, "centre_spacing_m": centre, "arm_separation_m": delta,
            "hold_s": hold, "absolute_nonlocal_phase_rad": meso_phase,
            "concurrence_for_initial_plus_plus": abs(sin(meso_phase / 2)),
            "closest_branch_light_crossing_s": (centre - delta) / C_LIGHT,
        },
    }


if __name__ == "__main__":
    results = {"countermodels": countermodels(), "gravity_estimates": gravity_estimates()}
    rendered = json.dumps(results, indent=2) + "\n"
    print(rendered, end="")
    Path(__file__).with_name("mediator-results.json").write_text(rendered)
