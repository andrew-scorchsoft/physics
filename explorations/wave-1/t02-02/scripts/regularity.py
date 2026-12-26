"""Theorem 3, steps 5 and 6: does the string's five-point residue really move into 11D?

At string level n, hold p3, p4, p5 fixed and turn the direction of p1-p2.  Split the residue
into a, b, c (see PROOF.md):  f+ = a+c+2b,  f- = a+c-2b,  g = a-c.  Write h for the part of the
direction at right angles to p3, p4, p5.  A regular 11D residue of top spin 2n-2 needs
    b = h * (odd polynomial, degree 2n-3)   and   c = h^2 * (even polynomial, degree 2n-4)
in the direction.  Over many choices of p3, p4, p5 (which also tilt the h axis), b/h and c/h^2
must therefore span at most the odd and even polynomials on the sphere of those degrees:
    level 1: 0 and 0,   level 2: 3 and 1,   level 3: 10 and 6   dimensions.
Uses the referee's residue formulas (referee/fivepoint_residues.py).  60 digits, not exact.
"""
import os, random, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "referee"))
import mpmath as mp
from fivepoint_residues import side, pair, br, rank

def draw(rnd): return mp.mpc(rnd.uniform(-1, 1), rnd.uniform(-1, 1))

def setup(n, rnd):
    """Spinors of legs 3, 4, 5 with (p3+p4+p5)^2 at level n."""
    l = [[draw(rnd), draw(rnd)] for _ in range(3)]; t = [[draw(rnd), draw(rnd)] for _ in range(3)]
    P = lambda: [[-sum(l[i][a]*t[i][b] for i in range(3)) for b in (0, 1)] for a in (0, 1)]
    Q = P(); c = mp.sqrt(-n/(Q[0][0]*Q[1][1]-Q[0][1]*Q[1][0])); t = [[c*x for x in v] for v in t]
    return l, t, P()

def abc(n, spect, turn):
    l, t345, P = spect; a, b, e = turn; d = (1+b*e)/a
    lam = [[a, e], [b, d]]+l
    inv = [[d, -b], [-e, a]]
    til = [[sum(inv[i][k]*P[k][j] for k in (0, 1)) for j in (0, 1)] for i in (0, 1)]+t345
    A = [[br(x, y) for y in lam] for x in lam]; B = [[br(x, y) for y in til] for x in til]
    s = [[A[i][j]*B[i][j] for j in range(5)] for i in range(5)]
    assert abs(s[0][1]+n) < 1e-40 and abs(sum(s[0])) < 1e-40
    r = lambda i, j: B[i][j]/A[i][j]
    rho = 1/(r(0, 1)**2*r(2, 3)*r(2, 4)*r(3, 4))      # PTbar = rho PT when the momenta are dependent
    u, v = side(lam, s, n), side(til, s, n)
    fp, fm, g = pair(u, u, s)*rho, pair(v, v, s)/rho, pair(u, v, s)
    h = A[0][1]*B[1][2]*A[2][3]*B[3][0]-B[0][1]*A[1][2]*B[2][3]*A[3][0]
    return ((fp+fm)/2+g)/2, (fp-fm)/4, ((fp+fm)/2-g)/2, h

def main():
    ok = True; tiny = mp.mpf(10)**-40
    for n, db, dc in ((1, 0, 0), (2, 3, 1), (3, 10, 6)):
        rt = random.Random(5); N = db+4; turns = [[draw(rt) for _ in range(3)] for _ in range(N)]
        B, C, H = [], [], []; size = 0
        for k in range(db+3):
            sp = setup(n, random.Random(100*n+k)); v = [abc(n, sp, x) for x in turns]
            size = max([size]+[max(abs(b), abs(c))/abs(a) for a, b, c, h in v])
            B.append([b/h for a, b, c, h in v]); C.append([c/h**2 for a, b, c, h in v]); H.append([1/h for a, b, c, h in v])
        if n == 1:
            good = size < tiny; print("level 1: b and c vanish:", good); ok &= good; continue
        unit = lambda M: [[x/max(map(abs, r)) for x in r] for r in M]
        rb, rc = rank(unit(B))[0], rank(unit(C))[0]
        def spoil(M):
            M = unit(M); M[0][0] *= 1+mp.mpf(10)**-6; return rank(M)[0]
        caught = spoil(B) > db and spoil(C) > dc
        # planted failure: dividing b by h twice must not look regular
        wrong = rank(unit([[x*k for x, k in zip(r, q)] for r, q in zip(B, H)]))[0]
        good = rb == db and rc == dc and caught and wrong > db
        print("level %d: b/h spans %d (allowed %d), c/h^2 spans %d (allowed %d), planted error caught: %s"
              % (n, rb, db, rc, dc, caught)); ok &= good
    return ok

if __name__ == "__main__":
    print("PASS" if main() else "FAIL")
