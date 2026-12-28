"""D175 laboratory audit. NumPy only. Run with python lab_check.py.

Failure tests: the work qubit or a friend retains an extra copy, a rewritable
endpoint behaves as a diagonal witness, or readout noise erases the separation.
Build the register amplitudes gate by gate. No samples or external data.
"""
from math import cos, exp, pi, sin, sqrt

import numpy as np

H = np.array([[1, 1], [1, -1]]) / sqrt(2)
X = np.array([[0, 1], [1, 0]])
Z = np.diag([1, -1])


def check(actual, expected):
    np.testing.assert_allclose(actual, expected, atol=1e-12, rtol=0)


def gate(state, matrix, target, *controls):
    """Apply a real single-qubit gate in place to a batch of state vectors."""
    index = [slice(None)] * state.ndim
    for wire in controls:
        index[wire] = 1
    index[target] = 0
    lo = state[tuple(index)]
    index[target] = 1
    hi = state[tuple(index)]
    lo[:], hi[:] = matrix[0, 0]*lo + matrix[0, 1]*hi, matrix[1, 0]*lo + matrix[1, 1]*hi


def instrument(sealed):
    # Logical word, friend, flag, work, outside witness. Each column is one input.
    a = np.zeros((2,)*11 + (8,))
    a.reshape(8, -1, 8)[:, 0, :] = np.eye(8)
    for i in range(3):
        gate(a, X, 3+i, i)  # encode
        if sealed:
            gate(a, X, 8+i, i)
        gate(a, X, 3+i, i)  # decode
        gate(a, H, i)
        gate(a, X, i)
    gate(a, X, 7, 0, 1)
    gate(a, X, 6, 7, 2)
    gate(a, X, 7, 0, 1)
    for i in range(3):
        gate(a, X, i)
        gate(a, H, i)
        gate(a, X, 3+i, i)  # re-encode
    a = a.reshape(8, 8, 2, 2, 8, 8)
    check(a[:, :, :, 1], 0)
    check(a[~np.eye(8, dtype=bool)], 0)  # two final accessible words agree
    v = np.moveaxis(a, [2, 4 if sealed else 1], [0, 1]).reshape(2, 8, -1, 8)
    effects = np.einsum("byki,bykj->byij", v, v)
    check(effects.sum(axis=(0, 1)), np.eye(8))
    return effects


def flag_test(sealed):
    e = instrument(sealed)
    basis = e.diagonal(axis1=-2, axis2=-1)  # flag, returned word, input word
    check(basis[1].sum(axis=0), 1/8)
    check(basis[1].diagonal()*8, 1 if sealed else 1/8)
    # Additional probe: compare the words 000 and 001 with opposite phases.
    pair = np.eye(8)[:, :2] @ H
    prob_zero = np.diag(pair.T @ e[:, 0].sum(axis=0) @ pair)
    check(prob_zero[0] - prob_zero[1], 0 if sealed else -3/16)

    # Prepare all eight sign choices. Average independent Z errors explicitly.
    signs = np.kron(np.kron(H, H), H)
    signed = np.einsum("byij,ik,jk->byk", e, signs, signs)
    check(signed.mean(axis=-1), basis.mean(axis=-1))
    for p, q in [(0, 0), (.02, .02), (.17, .03), (.5, .5), (1, 0), (0, 1)]:
        w = np.array([1-p, p])
        flips = np.kron(np.kron(w, w), w)
        output = np.zeros_like(signed)
        for mask, weight in enumerate(flips):
            output += weight * signed[:, :, np.arange(8) ^ mask]
        output = (1-q)*output + q/16
        passes = output[1].sum(axis=0)
        gap = passes[0] - passes.mean()
        errors = 1 - ((1-q)*basis + q/16).sum(axis=0).diagonal()
        check(passes.mean(), (1-q)/8 + q/2)
        check(gap, 0 if sealed else (1-q)*((1-p)**3 - 1/8))
        check(errors, 7*q/8 + (0 if sealed else (1-q)*7/32))
        if p == q == .02:
            print(f"sealed={sealed}  gap={gap:.8f}  worst error={errors.max():.8f}")
            if not sealed:
                # Even estimates at adverse edges of the confidence event cross.
                for systematic in (0, .02):
                    margin = .021 + systematic
                    r = errors.max() + 2*margin
                    ceiling = np.linalg.eigvalsh([[0, sqrt(r*(1-r))],
                                                  [sqrt(r*(1-r)), 6*r/7]])[-1]
                    lower = gap - 4*margin
                    assert lower > ceiling
                    print(f"{systematic=:.2f}  lower gap={lower:.8f}  ceiling={ceiling:.8f}")


def marker_file(angles, erase, all_x, p, f):
    a = np.zeros((2, 2, 2, 2, 2))
    a[0, 0, 0, 0, :] = 1
    gate(a, H, 0)
    gate(a, X, 1, 0)
    for wire, t in enumerate(angles, 2):
        rot = np.array([[cos(t), -sin(t)], [sin(t), cos(t)]])
        gate(a, rot, wire, 0)
        if wire in erase:
            gate(a, rot.T, wire, 0)
    gate(a[..., 1:], Z, 0)
    m = 4 if all_x else 2
    for j in range(m):
        gate(a, H, j)
    files = (a**2).reshape(2**m, -1, 2).sum(axis=1)
    # First column is noisy coherence. Second is fully phase-randomised.
    files = files @ np.array([[1-p, .5], [p, .5]])
    bit = np.array([[1-f, f], [f, 1-f]])
    channel = np.array([[1.]])
    for _ in range(m):
        channel = np.kron(channel, bit)
    check((channel @ files).sum(axis=0), 1)
    return channel @ files


def parity_gap(files):
    even = [i for i in range(len(files)) if i.bit_count() % 2 == 0]
    coherent, mixed = files[even].sum(axis=0)
    check(mixed, .5)
    return coherent - mixed


def markers():
    for p, f in [(0, 0), (.02, .01), (.41, .1), (.5, 0), (0, .5)]:
        gaps = []
        for erase in [(3,), (2,), (2, 3)]:
            files = marker_file((pi/2, pi/3), erase, False, p, f)
            gaps.append(parity_gap(files))
        both = marker_file((pi/2, pi/2), (), True, p, f)
        first_pair = both.reshape(4, 4, 2).sum(axis=1)
        check(first_pair[:, 0], first_pair[:, 1])
        gaps.extend([parity_gap(first_pair), parity_gap(both)])
        check(gaps, np.array([0, .25, .5, 0, .5])*(1-2*p)*(1-2*f)**np.array([2, 2, 2, 2, 4]))
        if p == .02:
            print("noisy marker and file gaps", np.array(gaps))


def benchmarks():
    for means, n, delta in [(20, 10000, .021), (10, 5000, .028)]:
        failure = 2*means*exp(-2*n*delta**2)
        assert failure < .01
        print(f"{means} means, failure bound {failure:.8f}")
    # Gaussian average of cos(ka), with dimensionless k in units of 1/r_C.
    k, w = np.polynomial.hermite.hermgauss(48)
    overlap = w @ np.cos(k*200/100) / sqrt(pi)
    check(overlap, exp(-1))
    exponents = (1-overlap)*1e-16*np.array([1e6, 1e12])
    print("illustrative GRW and CSL exponents", exponents)


if __name__ == "__main__":
    flag_test(False)
    flag_test(True)
    markers()
    benchmarks()
