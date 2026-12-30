"""P67 in FREEZE.md. Does splitting the controller change the static bond source?

Run with Python and NumPy. All readings are at u = 0, where the reference
gap and its negative derivative are both one. The common dial baseline
cancels. The empty spins remain in both energies, once per spin.
"""
from dataclasses import dataclass
from itertools import product

import numpy as np

I = np.eye(2)
X = np.array([[0., 1.], [1., 0.]])
Z = np.diag([1., -1.])
OPEN = np.diag([1., 0.])
WS = (1., 1.5, 2.)
HS = (.5, .75, 1.)
STEP = 1e-5


def embedded(a, spin, count):
    """Act on one flag in the tensor product of count flags."""
    return np.kron(np.kron(np.eye(2**spin), a), np.eye(2**(count-spin-1)))


def energy_matrix(vertices, u, matter_gap=10.):
    """Channel first, then flags. Use a positive matrix square root for each V."""
    n = len(vertices)
    flags = np.eye(2**n)
    s = np.sin(u)
    H = matter_gap * (1-s) * np.eye(2**(n+1))
    for j, V in enumerate(vertices):
        eig, basis = np.linalg.eigh(16*I - V @ V)
        root = (basis * np.sqrt(eig)) @ basis.T
        H += np.kron(4*I + V, flags)
        H -= np.kron(V + 4*s*I, embedded(X, j, n))
        H -= np.cos(u) * np.kron(root, embedded(Z, j, n))
    return H


def source(count):
    """Negative derivative of the full energy matrix at zero."""
    S = 10 * np.eye(2**(count+1))
    for j in range(count):
        S += 4 * np.kron(I, embedded(X, j, count))
    return S


def lowest(vertices, u, matter_gap=10.):
    return np.linalg.eigvalsh(energy_matrix(vertices, u, matter_gap))[0]


def reading(vertices):
    energies, vectors = np.linalg.eigh(energy_matrix(vertices, 0.))
    ground = vectors[:, 0]
    q = ground @ source(len(vertices)) @ ground
    fd = (lowest(vertices, -STEP) - lowest(vertices, STEP)) / (2*STEP)
    return energies[0], energies[1]-energies[0], q, fd


def empty(count):
    return (np.zeros_like(I),) * count


def curvature(count):
    step = 1e-3
    em, e0, ep = (lowest(empty(count), u, 0.) for u in (-step, 0., step))
    return (ep - 2*e0 + em) / step**2


@dataclass(frozen=True)
class Row:
    kind: str
    w: float
    h: float
    binding: float
    gap: float
    dq: float
    fd_error: float

    @property
    def defect(self):
        return self.dq - self.binding

    @property
    def relative(self):
        return self.defect / self.binding if self.binding else np.nan


def evaluate(kind, w, h):
    V1, V2 = -w*OPEN, h*X
    vertices = (V1 + V2,) if kind == "single" else (V1, V2)
    sep, _, qs, fs = reading(empty(len(vertices)))
    bound, gap, qb, fb = reading(vertices)
    error = max(abs(qs-fs), abs(qb-fb), abs((qs-qb)-(fs-fb)))
    return Row(kind, w, h, sep-bound, gap, qs-qb, error)


def main():
    controls = [evaluate("single", w, h) for w, h in product(WS, HS)]
    controls += [evaluate("commute", w, 0.) for w in WS]
    split = [evaluate("split", w, h) for w, h in product(WS, HS)]
    rows = controls + split
    print("kind     w    h              B             gap        Qsep-Qbound"
          "            dQ-B          (dQ-B)/B       FD err")
    for r in rows:
        print(f"{r.kind:7} {r.w:.1f} {r.h:.2f} {r.binding:15.11f} {r.gap:15.11f}"
              f" {r.dq:17.11f} {r.defect:+16.9e} {r.relative:+16.9e} {r.fd_error:12.4e}")

    peak = max(split, key=lambda r: abs(r.relative))
    ctrl = max(abs(r.defect) for r in controls)
    fd = max(r.fd_error for r in rows)
    curves = [curvature(n) for n in (1, 2)]
    print(f"max split |(dQ-B)/B| = {abs(peak.relative):.12g} at w={peak.w}, h={peak.h}"
          f" (signed {peak.relative:+.12g})")
    print(f"max control |dQ-B| = {ctrl:.5e}, max derivative discrepancy = {fd:.5e}")
    print(f"empty curvature (one, two) = {curves[0]:+.5e}, {curves[1]:+.5e}")

    # The relative threshold concerns just the maximum. Report all failed
    # requirements before returning a non-zero exit status.
    misses = []
    for r in rows:
        tag = f"{r.kind} w={r.w} h={r.h}"
        if not r.fd_error < 1e-7:
            misses.append(f"{tag} derivative discrepancy {r.fd_error}")
        if r.kind == "split":
            if not 0.8 <= r.binding <= 5:
                misses.append(f"{tag} binding {r.binding}")
            if not r.gap > 0.1:
                misses.append(f"{tag} gap {r.gap}")
        elif not abs(r.defect) < 1e-8:
            misses.append(f"{tag} control error {r.defect}")
    for n, value in enumerate(curves, start=1):
        if not abs(value) < 1e-5:
            misses.append(f"{n} empty flags, curvature {value}")
    if not abs(peak.relative) > 1e-5:
        misses.append(f"split maximum {abs(peak.relative)}")
    if misses:
        raise SystemExit("P67 FAIL\n" + "\n".join(misses))
    print("P67 PASS (no missed requirements)")


if __name__ == "__main__":
    main()
