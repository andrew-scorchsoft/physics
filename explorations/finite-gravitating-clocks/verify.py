"""P45, frozen at 2e949c65. Run with Python 3, NumPy and SymPy.

OpenAI Codex, independent test, 29 December 2026.
"""
import numpy as np
import sympy as sp

TOL = 1e-11
CASES = ("none", "single", "independent", "copied")


def seal(case, s):
    """Conditional memory ket. The copied case acts on one mark and a blank."""
    bit = np.array([3., 1.] if s == 0 else [1., 3.]) / np.sqrt(10)
    if case == "none":
        return np.ones(1)
    if case == "single":
        return bit
    if case == "independent":
        return np.kron(bit, bit)
    if case == "copied":
        return np.kron(bit, [1, 0])[[0, 1, 3, 2]]  # controlled NOT
    raise ValueError(case)


def trials(case, t, sign):
    """Return signed bias and conditional bit errors from the joint density."""
    j, s = np.repeat(np.arange(3), 2), np.tile([0, 1], 3)
    c = np.sqrt([1/8, 3/4, 1/8]) * np.exp(1j * np.pi * np.array([0, 0, 2]) / 4)
    ket = np.kron(c, np.array([1, sign]) / np.sqrt(2))
    # Four phase rotations exactly twirl total excitations 0 through 3.
    rotated = ket * np.exp(0.5j * np.pi * np.outer(np.arange(4), j+s))
    rho = rotated.T @ rotated.conj() / 4
    gate = np.diag(np.exp(1j * t * j * s))
    attach = np.column_stack([np.kron(v, seal(case, bit))
                              for v, bit in zip(np.eye(6), s)])
    op = attach @ gate
    joint = op @ rho @ op.conj().T
    m = len(joint) // 6
    visible = np.trace(joint.reshape(6, m, 6, m), axis1=1, axis2=3)

    # Effects for guessing the input sign, including half weight at both ends.
    effect = np.diag([0.5, 0, 0, 0, 0, 0.5]).astype(complex)
    for r in (1, 2):
        v = np.zeros(6, complex)
        v[2*r] = 1
        v[2*r-1] = sign * np.exp(0.5j * (t - np.pi/2))
        effect += np.outer(v, v.conj()) / 2
    bias = 2 * np.trace(effect @ visible) - 1

    # Separate calibration readout in the signal and memory basis.
    probs = np.diag(joint).real.reshape(3, 2, m).sum(axis=0)
    errors = []
    for bit, row in enumerate(probs):
        for k in range(m.bit_length() - 1):
            wrong = ((np.arange(m) >> k) & 1) != bit
            errors.append(row[wrong].sum() / row.sum())
    return bias, errors


def network(source):
    key = np.kron([-1, 0, 1], [0, np.pi/2])
    state = np.exp(1j * key) * np.kron(source, np.ones(2) / np.sqrt(2))
    out = state.reshape(3, 2) @ np.array([1., -1.]) / np.sqrt(2)
    return np.vdot(out, out)


def exact(case, index):
    """Sum squared projection amplitudes by sector and final memory string."""
    a, b = sp.sqrt(2)/4, sp.sqrt(3)/2
    left, right = {
        "none": ([1], [1]),
        "single": ([3, 1], [1, 3]),
        "independent": ([9, 3, 3, 1], [1, 3, 3, 9]),
        "copied": ([3, 0, 0, 1], [1, 0, 0, 3]),
    }[case]
    phase = [1, sp.I, -1][index]
    u = [(1+sp.I)/sp.sqrt(2), 1, (1-sp.I)/sp.sqrt(2)][index]
    correct = a**2/2  # two one-dimensional sectors, random guessing
    for x, y in zip(left, right):
        for amp in (b*x + u*a*y, sp.I*a*x + u*phase*b*y):
            correct += sp.expand_complex(amp * amp.conjugate()) / (4 * sum(v*v for v in left))
    return sp.simplify(2*correct - 1)


def main():
    deviations = []

    def check(label, observed, expected):
        delta = abs(observed - complex(expected))
        if not delta <= TOL:
            raise AssertionError((label, observed, expected))
        deviations.append(delta)

    for case, factor in zip(CASES, [1, sp.Rational(3, 5), sp.Rational(9, 25), sp.Rational(3, 5)]):
        row = []
        for index, radicand in enumerate([3, 6, 3]):
            target = factor * sp.sqrt(radicand)/4
            if sp.simplify(exact(case, index) - target) != 0:
                raise AssertionError(("exact bias", case, index))
            for sign in (-1, 1):
                bias, errors = trials(case, index*np.pi/2, sign)
                check((case, index, sign), bias, target)
                for k, err in enumerate(errors):
                    check(("calibration", case, index, sign, k), err, sp.Rational(1, 10))
            row.append(f"{bias.real:.12f}")
        print(f"{case:12s}", *row)

    for source, den in (([1, np.sqrt(6), 1j], 8), ([1, np.sqrt(2), 1], 4)):
        failure = network(np.array(source) / np.sqrt(den))
        check(("return", den), failure, sp.Rational(1, den))
        print(f"return failure 1/{den}: {failure.real:.12f}")
    print(f"{len(deviations)} numerical checks, max error {max(deviations):.3g}")
    print("12 exact bias checks passed")


if __name__ == "__main__":
    main()
