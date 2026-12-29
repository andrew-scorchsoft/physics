"""P51 primary replay. See FREEZE.md. Python 3.12, NumPy, SciPy. No data files.

OpenAI Codex, 29 December 2026. Test an unchanged programme across cuts,
including the unobserved part of each input, before interpreting the time bill.
"""
import json
import math
import random
import sys
from collections import defaultdict

import numpy as np
from scipy.linalg import expm

TOL = 2e-9
errors = defaultdict(float)
failures = []
midpoints = []
count = 0


def emit(case, **fields):
    print(json.dumps(dict(case=case, **fields), allow_nan=False, separators=(',', ':')))


def check(kind, value, target, labels):
    global count
    count += 1
    error = float(np.max(np.abs(value - target)))
    errors[kind] = max(error, errors[kind])
    if not error <= TOL:
        failures.append((kind, labels, error))


def require(kind, condition, labels):
    if not condition:
        failures.append((kind, labels))


def norm2(v):
    return float(np.vdot(v, v).real)


def allocation(r):
    # Integer masses avoid rounding floor(M p_j/2) at the boundary.
    masses = [math.comb(r, j) for j in range(r+1)]
    denom = 1 << r
    total = (r+1) * r**2
    mult = [r**2//2 + total*q//(2*denom) for q in masses]
    cycles, partial = divmod(total - sum(mult), r+1)
    mult = [k + cycles + (j < partial) for j, k in enumerate(mult)]
    assert sum(mult) == total
    equal = math.sqrt(max(masses)/(denom*r**2))
    refined = math.sqrt(max(q/(denom*g) for q, g in zip(masses, mult)))
    require("allocation", refined <= math.sqrt(2/total) and refined < equal, r)
    emit("allocation", r=r, equal=equal, refined=refined)
    # Subnormal tails of the largest case contribute much less than TOL.
    return np.sqrt([q / denom for q in masses])


def interfere(coords, band, phase, packet, right):
    """Logical fixed right flip, vacuum or packet on the two input lines.

    At the comparing output the only surviving logical distinction is
    whether the saturated programme applied a phase to the marked pairs.
    This tests the reduced ideal comparison, not the physical U compiler.
    """
    vacuum = np.zeros_like(coords)
    vacuum[0] = 1
    pair = np.outer(coords, coords) if packet else np.outer(vacuum, vacuum)
    arm = np.stack([pair, pair]) / math.sqrt(2)
    # In a common ordering of the right outputs, both are on the same
    # programme string. Its flip is independent of the late cut.
    if right:
        arm[1, band] *= phase
    overlap = 2*np.vdot(arm[0], arm[1])
    plus, minus = (arm[0]+arm[1])/math.sqrt(2), (arm[0]-arm[1])/math.sqrt(2)
    y_plus = (arm[0]-1j*arm[1])/math.sqrt(2)
    return overlap, np.stack([plus, minus]), norm2(y_plus)


def packet_series(r, end, amplitudes):
    n = int((end-1)*math.isqrt(r)/3)
    grid = np.linspace(1, end, n+1)
    offsets = (np.arange(r+1) - r/2) * math.pi / 4

    def packet(a):
        return amplitudes * np.exp(-1j*a*offsets)

    columns = np.column_stack([packet(a) for a in grid])
    lam, vectors = np.linalg.eigh(columns.conj().T @ columns)
    assert np.all(lam > 0)
    frame = columns @ ((vectors / np.sqrt(lam)) @ vectors.conj().T)
    check("frame", frame.conj().T @ frame, np.eye(n+1), (r, end))
    rng = random.Random(292612 + r + 100*int(4*(end-1)))
    cuts = list(np.linspace(1, end, 4*n+1))
    cuts.extend(1+(end-1)*rng.random() for _ in range(37))
    lo = {0: 1., 2: 1.}
    for k, a in enumerate(cuts):
        v = packet(a)
        projection = frame.conj().T @ v
        # Only one residual vector per flavour is ever occupied in this
        # trial. It is orthogonal to the entire fixed detector frame.
        residual = v - frame @ projection
        coords = np.r_[0j, projection, np.linalg.norm(residual)]
        check("residual", norm2(coords), 1, (r, end, k))
        measured = {}
        for b in (0, 2):
            band = np.zeros((n+3, n+3), bool)
            i, j = np.indices((n+1, n+1))
            band[1:-1, 1:-1] = abs(i-j) <= b
            p = sum(abs(x*y)**2 for u, x in enumerate(projection)
                    for t, y in enumerate(projection) if abs(u-t) <= b)
            for phase in (-1, 1j):
                for has_packet, right in ((False, False), (False, True),
                                          (True, False), (True, True)):
                    tag = (r, end, k, b, str(phase), has_packet, right)
                    z, out, y = interfere(coords, band, phase, has_packet, right)
                    target = 1+(phase-1)*p if has_packet and right else 1
                    check("overlap", z, target, tag)
                    check("quadrature", y, (1+target.imag)/2, tag)
                    check("minus", norm2(out[1]), (1-target.real)/2, tag)
                    check("total", norm2(out), 1, tag)
                    if has_packet and right:
                        if phase == -1:
                            measured[b] = norm2(out[1])
                            lo[b] = min(lo[b], measured[b])
                        if k == 2:
                            midpoints.append((tag, out, (1-target.real)/2))
        emit("packet", r=r, end=end, a=a, p0=measured[0], p2=measured[2])
    require("range two", lo[2] > 0.80, (r, end, lo[2]))
    require("range zero", lo[0] < 0.65, (r, end, lo[0]))


def delivered(clock, m, output):
    """Valid flag at m. The orthogonal invalid sector is retained in the norm.

    Given a logical state with first axis = outcome, the receiver copies
    that bit to a fresh mailbox, conditioned on cursor position >= m.
    """
    erased = clock[:m, None, None] * output.reshape(1, 2, -1)
    read = clock[m:, None, None] * output.reshape(1, 2, -1)
    return norm2(erased), norm2(read[:, 0]), norm2(read[:, 1])


def clocks():
    records = []
    for L in (32, 128):
        j = np.arange(L)
        w = np.sqrt((j+1)*(L-j))/2
        H = np.diag(w, 1) + np.diag(w, -1)
        for s in (2/3, 3/4, 5/6, 1, 13/12):
            clock = expm(-1j*math.pi*s*H)[:, 0]
            prob = math.sin(math.pi*s/2)**2
            for m in (3*L//4, 7*L//8):
                tag = (L, m, s)
                d = norm2(clock[m:])
                formula = sum(math.comb(L, k)*prob**k*(1-prob)**(L-k)
                              for k in range(m, L+1))
                check("clock", d, formula, tag)
                if s == 1:
                    check("endpoint", d, 1, tag)
                if s == 5/6 and L == 128:
                    require("port", d > 63/64 if m == 96 else d < 63/64, tag)
                emit("clock", L=L, m=m, s=s, d=d)
                records.append((tag, d))
                # A perfect nonempty test copies the A occupation bit.
                quiet = np.array([[1., 0.], [0., 0.]])
                named = np.array([[0., 0.], [0., 1.]])
                q = delivered(clock, m, quiet)[2]
                check("named", delivered(clock, m, named)[2] - q, formula, tag)
                for label, out, ideal in midpoints:
                    err, plus, minus = delivered(clock, m, out)
                    check("erasure", err, 1-formula, (tag, label))
                    check("unconditional", minus, formula*ideal, (tag, label))
                    check("readout", err+plus+minus, 1, (tag, label))
                    # A,C always occupied here, including outside the frame.
                    p = delivered(clock, m, np.stack([np.zeros_like(out), out]))
                    check("packet", p[2] - q, formula, (tag, label))
    return records


def markers(records):
    for M in (64, 128):
        # One bank of M initially empty pointers. Only vacuum and M
        # one-hot outputs are populated. K refers to the number of banks.
        pointer = np.column_stack([np.full(M, 1/8), math.sqrt(63/64)*np.eye(M)])
        # Compute the bath state after projection onto the uniform packet.
        # Each input contributes both a 1/sqrt(M) ket and the same bra.
        for K in (0, 1, 2, "copy"):
            if K == 0:
                bath = np.ones(1)
            elif K == 1:
                bath = pointer.sum(axis=0)/M
            elif K == 2:
                bath = pointer.T @ pointer/M
            else:
                # Copy the first bank in the computational basis.
                bath = np.diag(pointer.sum(axis=0)/M)
            miss = norm2(bath)
            expected = 1/M + (1-1/M)*64.**(-(1 if K == "copy" else K))
            check("marker", miss, expected, (M, K))
            for tag, d in records:
                failure = (1-d)+d*miss
                check("retained loss", failure, 1-d*(1-expected), (tag, M, K))
            emit("marker", M=M, K=K, miss=miss)


def main():
    for r in (144, 576, 2304):
        amplitudes = allocation(r)
        for end in (2., 2.25):
            packet_series(r, end, amplitudes)
    markers(clocks())
    emit("summary", checks=count, worst=max(errors.values()), failures=failures)
    if failures:
        sys.exit(1)


if __name__ == "__main__":
    main()
