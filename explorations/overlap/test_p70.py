"""Run the entire synthetic P70 forecast in FREEZE.md (NumPy and SciPy)."""
import os
for library in ("OPENBLAS", "MKL", "OMP", "BLIS"):
    os.environ[library + "_NUM_THREADS"] = "1"

from itertools import product
from typing import NamedTuple

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import eigsh


PREFIX = (1.5, 0.5, 1, 1.25, 0.75, 1.5, 1, 0.5)
A, B = PREFIX[:4], (1.5, 1.25, 1, 0.5)
CASES = list(product((0.5, 1., 1.5), repeat=2)) + [A, PREFIX[:6], PREFIX, B]
EPS = 1e-4


def green():
    """Restricted Dirichlet inverse for K=1, sites (5..12, 9, 9)."""
    k = np.pi * np.arange(1, 18) / 18
    eig = 2 - 2*np.cos(k)
    x = np.sin(np.outer(np.arange(5, 13), k)) / 3
    w = (np.sin(9*k) / 3)**2
    denominator = eig[:, None, None] + eig[None, :, None] + eig[None, None, :]
    return (x * np.einsum("ijk,j,k->i", 1/denominator, w, w)) @ x.T


def projectors(m, basis):
    """Flag 0 selectors and flag flips times R, in flag x matter order."""
    assert basis in ("full", "logical", "zz")
    n = m//2 if basis == "logical" else m+1
    I, X, Z = np.eye(2), np.array([[0., 1.], [1., 0.]]), np.diag([1., -1.])

    def tensor(factors, size):
        op = np.array([[1.]])
        for j in range(size):
            op = np.kron(op, factors.get(j, I))
        return sparse.csr_matrix(op)

    flags = np.arange(2**m)
    selectors, hops = [], []
    for i in range(m):
        if basis == "logical":
            a = i//2
            # tensor only visits sites 0,...,n-1, dropping the final extra X.
            pauli = {a: X, a+1: X} if i % 2 else {a: Z}
        else:
            pauli = {i: Z, i+1: X if basis == "full" else Z}
        r = (sparse.eye(2**n) + tensor(pauli, n)) / 2
        flip = sparse.csr_matrix((np.ones(len(flags)), (flags, flags ^ (1 << i))))
        hops.append(sparse.kron(flip, r, format="csr"))
        selectors.append(np.repeat(1 - ((flags >> i) & 1), 2**n))
    return np.array(selectors), hops


class Reading(NamedTuple):
    E: float
    Q: float
    field: float
    residual: float


def measure(G, b, u, energy, q):
    total = energy + (u-b) @ np.linalg.solve(G, u-b) / 2
    return Reading(total, q.sum(), abs(u).max(), abs(u-b-G@q).max())


def separated(G, J, delta):
    # A nonzero flag would cost at least delta, more than the u=0 trial.
    assert delta > J.sum()
    u = np.linalg.solve(np.eye(len(J)) + G*J/2, G@J)
    s = 1-u/2
    return measure(G, 0., u, J @ (s*s), J*s)


def joined(G, J, delta, b=0., basis="logical", contact=0.):
    selectors, hops = projectors(len(J), basis)
    shifts = delta * (len(J) - selectors.sum(axis=0)) + contact
    roots = np.sqrt(delta*J)
    u = np.full(len(J), b)
    v = np.ones(len(shifts))
    for _ in range(50):
        s = 1-u/2
        H = sparse.diags(shifts + (J*s*s) @ selectors, format="csr")
        for w, hop in zip(roots*s, hops):
            H = H - w*hop
        if len(v) <= 64:
            v = np.linalg.eigh(H.toarray())[1][:, 0]
        else:
            v = eigsh(H, k=1, which="SA", v0=v, tol=1e-13)[1][:, 0]
        q = J*s * (selectors @ (v*v)) - roots * np.array([v @ (hop@v) for hop in hops])/2
        value = measure(G, b, u, v @ (H@v), q)
        if value.residual < 1e-12:
            return value
        u = b + G@q
    raise ArithmeticError(f"stationarity failed {J} {delta} {b} {value}")


def main():
    kernel = green()
    misses, measurements, fd, blocked_checks = [], [], [], []

    def check(ok, name):
        if not ok:
            misses.append((case, name))

    def blocked(W):
        g = kernel[:1, :1]/K
        J = np.array([W / (1-g[0, 0]*W/2)])
        out = separated(g, J, delta)
        measurements.append(out)
        blocked_checks.append(abs(out.Q-out.E))
        check(abs(out.Q-out.E) < 1e-7 and abs(out.E-W) < 1e-7, "blocked")
        return out

    def probe(G, J, **options):
        c, lo, hi = [joined(G, J, delta, b, **options) for b in (0., -EPS, EPS)]
        measurements.extend([c, lo, hi])
        fd.append(abs(c.Q-(lo.E-hi.E)/(2*EPS)))
        check(fd[-1] < 2e-6, f"central difference {options}")
        return c

    def span(data):
        return f"{min(data):.10g}..{max(data):.10g}"

    print("K delta links | E_c Q_c E_s B D D/E_c |D_B|/B |D_B+D| |fd-Q|")
    ratios, relative = [], {}
    for K, delta in product((16, 64), (32, 128)):
        results = {}
        for links in CASES:
            case = K, delta, links
            J = np.array(links)
            G = kernel[:len(J), :len(J)] / K
            s = separated(G, J, delta)
            measurements.append(s)
            c = probe(G, J)
            blocked_checks.append(abs(s.Q-s.E))
            binding = s.E-c.E
            d = c.Q-c.E
            db = s.Q-c.Q-binding
            rel, rel_b = d/c.E, abs(db)/binding
            results[links] = c, rel, rel_b
            print(K, delta, links, "|", *(f"{x:.11g}" for x in
                  (c.E, c.Q, s.E, binding, d, rel, rel_b, abs(db+d), fd[-1])), flush=True)
            check(blocked_checks[-1] < 1e-7, "separated charge")
            check(c.E > .01 and binding > .15, "energy")
            check(1e-6 < rel < .18 and rel_b < .08 and abs(db+d) < 1e-7, "errors")
            if delta == 32:
                relative[K, links] = rel
            else:
                ratios.append(relative[K, links]/rel)
                check(2.5 < ratios[-1] < 5.5, "ratio")

        print("ranges", K, delta, span([v[1] for v in results.values()]),
              span([v[2] for v in results.values()]))
        case = K, delta, "match"
        a, b = results[A][0], results[B][0]
        W = max(a.E, b.E)
        wa, wb = blocked(W-a.E), blocked(W-b.E)
        match = abs((a.E+wa.E)-(b.E+wb.E))
        gap = abs((a.Q+wa.Q)-(b.Q+wb.Q))
        solo = blocked(a.E)
        print("matched", K, delta, "E", W, "E_diff", match, "Q_diff", gap,
              "matched Qs", a.Q+wa.Q, b.Q+wb.Q, "A_vs_one", abs(a.Q-solo.Q))
        check(match < 1e-7 and gap > 1e-6 and abs(a.Q-solo.Q) > 1e-5, "match")

        if (K, delta) == (16, 32):
            case = K, delta, "controls"
            G, J = kernel[:2, :2]/K, np.ones(2)
            c = results[(1., 1.)][0]
            full = probe(G, J, basis="full")
            zz = probe(G, J, basis="zz")
            contact = probe(G, J, contact=.1)
            shift = contact.Q-contact.E-(c.Q-c.E)
            print("full - logical", full.E-c.E, full.Q-c.Q, "ZZ", zz.E, zz.Q,
                  "contact", shift, contact.Q-c.Q)
            check(max(abs(full.E-c.E), abs(full.Q-c.Q)) < 1e-7, "logical")
            check(max(abs(zz.E), abs(zz.Q)) < 1e-7, "zz")
            check(max(abs(shift+.1), abs(contact.Q-c.Q)) < 1e-7, "contact")
    case = "all"
    field = max(x.field for x in measurements)
    residual = max(x.residual for x in measurements)
    check(field < .2 and residual < 1e-7, "field and stationarity")
    print("ratios", len(ratios), span(ratios))
    print("maximum field", field, "residual", residual,
          "separated error", max(blocked_checks), "central difference error", max(fd))
    print("cases", len(CASES)*4, "derivatives incl. controls", len(fd), "misses", misses)
    if misses:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
