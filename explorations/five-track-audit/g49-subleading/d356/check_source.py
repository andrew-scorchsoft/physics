"""D356 RESIDUAL. Exact formal checks, without a string field regulator."""
from itertools import combinations_with_replacement
import sympy as s


def check_powers():
    for disks in range(1, 8):
        for spheres in range(5):
            for loops in range(4):
                for open_edges in range(disks+loops):
                    closed_edges = disks+spheres-1+loops-open_edges
                    order = -disks-2*spheres+open_edges+2*closed_edges
                    assert order == -1+loops+(closed_edges-spheres)
                    assert order >= -1+loops
                    if order == -1:
                        assert open_edges == disks-1 and not loops
    # The residual open self-sew at Euler zero acts on a disk.
    orders = [-2, -1, 0, 1]
    assert [p for p in orders if 1+p == 0] == [-1]
    assert [(p,r) for p in orders[1:] for r in orders[1:] if p+r+1 == 0] == [(-1,0),(0,-1)]
    assert [(p,r) for p in orders for r in orders if p+r+2 == 0] == [(-2,0),(-1,-1),(0,-2)]


def add(*terms):
    out = {}
    for term in terms:
        for mask, coeff in term.items():
            out[mask] = out.get(mask, 0) + coeff
    return {mask:s.expand(c) for mask,c in out.items() if s.expand(c) != 0}


def times(c, form):
    return add({k:c*v for k,v in form.items()})


def wedge(left, right):
    result = {}
    for m,x in left.items():
        for n,y in right.items():
            if m & n:
                continue
            inv = sum((m >> (i+1)).bit_count() for i in range(n.bit_length()) if n >> i & 1)
            result[m|n] = result.get(m|n, 0) + (-1)**inv*x*y
    return add(result)


def d(form, i):
    return {m^(1<<i):(-1)**((m&((1<<i)-1)).bit_count())*v
            for m,v in form.items() if m >> i & 1}


def dot(a,b):
    return add(*(wedge(x,y) for x,y in zip(a,b)))


def check_source_delta():
    j = s.Symbol("j")
    pure, mixed, test, shift = [s.Function(t)(j) for t in ("p","m","o","v")]
    # O can carry a physical delta. Its derivative belongs in both terms.
    joint = s.diff(shift*pure*mixed*test,j)
    reference = mixed*s.diff(shift*pure*test,j)
    assert s.expand(joint-reference-shift*pure*test*s.diff(mixed,j)) == 0
    # Odd gamma_i (bits 0..7), fixed value eta_i (bits 8..15).
    delta = {0:1}
    for i in range(8):
        delta = wedge(delta, {1<<i:1, 1<<(i+8):-1})
    def integral(form):
        return {m>>8:v for m,v in form.items() if m&255 == 255}
    for m in range(256):
        assert integral(wedge(delta,{m:1})) == {m:1}
        for i in range(8):
            if m >> i & 1:
                # Integration by parts against an even delta.
                assert integral(wedge(d(delta,i),{m:1})) == times(-1,d({m:1},i))


def check_ward():
    # D353 and SWY alternating basis. Exterior forms are mask -> coefficient.
    L = []
    for phase in (1,s.I):
        for j in range(3):
            a,b = (j+1)%3,(j+2)%3
            c = s.conjugate(phase)
            entries = [(a,b,phase),(b,a,-phase),(3,j,c),(j,3,-c)]
            L.append({(1<<r)|(1<<(t+4)):s.I*z/2 for r,t,z in entries})
    ll = dot(L,L)
    rows = []
    for i in range(8):
        U = [d(v,i) for v in L]
        UL = dot(U,L)
        # R=3 Z²-h L²/2 and D=U.d_chi/2. Polarise h D R - 4 (D h) R.
        coeff = {k:{} for k in combinations_with_replacement(range(6),3)}
        for a in range(6):
            aux = add(times(3,wedge(L[a],UL)),times(s.Rational(3,2),wedge(U[a],ll)))
            for b in range(6):
                key = tuple(sorted((a,b,b)))
                coeff[key] = add(coeff[key],aux)
                for c in range(6):
                    key = tuple(sorted((a,b,c)))
                    coeff[key] = add(coeff[key],times(-12,wedge(U[a],wedge(L[b],L[c]))))
        assert not any(coeff.values())
        # At chi=e_0, h=1 and A=U[0]. A times R detects P3.
        R = add(times(3,wedge(L[0],L[0])),times(-s.Rational(1,2),ll))
        H = wedge(U[0],R)
        assert H and {m.bit_count() for m in H} == {5}
        assert wedge(R,R) == {255:s.Rational(15,2)}
        assert not wedge(U[0],{255:1})
        rows.append([H.get(m,0) for m in range(256) if m.bit_count()==5])
        bvar = s.Symbol("b",nonzero=True)
        for a in range(6):
            assert not add(d(times(-s.pi/(2*bvar),L[a]),i),times(s.pi/(2*bvar),U[a]))
    assert s.Matrix(rows).rank() == 8


if __name__ == "__main__":
    check_powers()
    check_source_delta()
    check_ward()
    print("Euler grading, full even derivative, 256 odd delta tests and eight independent degree-five rows: PASS")
