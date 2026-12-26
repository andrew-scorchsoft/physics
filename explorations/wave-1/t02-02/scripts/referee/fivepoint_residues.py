"""Referee test of PROOF.md Theorem 3, steps 3 and 6 (not tested by the author).

At string level n the five-point functions f+ = PT.S.PT, f- = PTb.S.PTb and
g = PT.S.PTb must have a residue in s12 that is a polynomial of degree <= 2n-2
in the direction of p1-p2, even under 1<->2.  In a 4D slice the direction lives
on a sphere, so the residue must lie in a space of dimension
sum_{J=0,2,..,2n-2} (2J+1) = 1, 6, 15 at levels 1, 2, 3.
We keep p3, p4, p5 fixed, turn p1-p2 at random and measure the rank.

Open-string integrand: Mafra-Schlotterer-Stieberger five-point formula, z1=0,
z4=1, z5=infinity, z2=x, z3=y.  Residue: x^(n-1) coefficient on each side, then
a closed-form complex beta integral over y.
"""
import mpmath as mp, random
mp.mp.dps = 60
rnd = random.Random(11)
R = lambda: mp.mpc(rnd.uniform(-1, 1), rnd.uniform(-1, 1))
br = lambda a, b: a[0]*b[1]-a[1]*b[0]

def PT(l, o):
    r = mp.mpf(1)
    for i in range(5): r *= br(l[o[i]], l[o[(i+1) % 5]])
    return 1/r

def side(l, s, n):
    """Laurent coefficients in y of the x^(n-1) term: dict power -> value"""
    A, B = PT(l, (0, 1, 2, 3, 4)), PT(l, (0, 2, 1, 3, 4))
    s12, s13, s23, s24 = s[0][1], s[0][2], s[1][2], s[1][3]
    # 1/z12=-1/x, 1/z13=-1/y, 1/z23=1/(x-y)=-(1/y) sum (x/y)^k
    L = {}                                  # (px, py) -> coeff
    def add(px, py, c): L[px, py] = L.get((px, py), 0)+c
    add(-1, -1, s12*s13*(A+B))
    for k in range(n+1):
        add(k-1, -1-k, s12*s23*A)           # (-1/x)(-(1/y)(x/y)^k)
        add(k, -2-k, -s13*s23*B)            # (-1/y)( 1/z32 = +(1/y)(x/y)^k )
    out = {}
    for (px, py), c in L.items():
        need = n-1-px
        for i in range(need+1):             # (1-x/y)^s23 (1-x)^s24
            t = c*mp.binomial(s23, i)*(-1)**i*mp.binomial(s24, need-i)*(-1)**(need-i)
            out[py-i] = out.get(py-i, 0)+t
    return out

def pair(u, v, s):
    a, b = s[0][2]+s[1][2], s[2][3]
    I = lambda m, k: (mp.gamma(1+a+m)*mp.gamma(1+b)*mp.gamma(-1-a-b-k)
                      / (mp.gamma(-a-k)*mp.gamma(-b)*mp.gamma(2+a+b+m)))
    return sum(c*d*I(m, k) for m, c in u.items() for k, d in v.items())

def rank(rows):
    sv = mp.svd_c(mp.matrix(rows), compute_uv=False)
    sv = [abs(x) for x in sv]
    return sum(x > sv[0]*mp.mpf(10)**-25 for x in sv), sv

def test(n, npts):
    l345 = [[R(), R()] for _ in range(3)]; t345 = [[R(), R()] for _ in range(3)]
    P = [[-sum(l345[i][a]*t345[i][b] for i in range(3)) for b in (0, 1)] for a in (0, 1)]
    d = P[0][0]*P[1][1]-P[0][1]*P[1][0]
    c = mp.sqrt(-n/d); t345 = [[c*x for x in t] for t in t345]
    P = [[c*x for x in r] for r in P]; d = P[0][0]*P[1][1]-P[0][1]*P[1][0]
    c = -n/d; t345 = [[c*x for x in t] for t in t345] if abs(d+n) > 1e-30 else t345
    vals = {k: [] for k in ("f+", "f-", "g")}; planted = []
    for _ in range(npts):
        a, b, e = R(), R(), R(); L = [[a, b], [e, (1+b*e)/a]]     # columns = lambda_1, lambda_2
        l1, l2 = [L[0][0], L[1][0]], [L[0][1], L[1][1]]
        inv = [[L[1][1], -L[0][1]], [-L[1][0], L[0][0]]]
        t = [[sum(inv[i][k]*P[k][j] for k in (0, 1)) for j in (0, 1)] for i in (0, 1)]
        lam = [l1, l2]+l345; til = t+t345
        s = [[br(lam[i], lam[j])*br(til[i], til[j]) for j in range(5)] for i in range(5)]
        assert abs(s[0][1]+n) < 1e-40 and abs(sum(s[2])) < 1e-40
        u, v = side(lam, s, n), side(til, s, n)
        vals["f+"].append(pair(u, u, s)); vals["f-"].append(pair(v, v, s)); vals["g"].append(pair(u, v, s))
        planted.append(L)
    return vals

def sphere_basis(L, J):
    """degree-J polynomials in the direction: weight-zero monomials of l1^J l2^J"""
    a, b, c, d = L[0][0], L[0][1], L[1][0], L[1][1]              # l1=(a,c), l2=(b,d)
    x, y, z = a*b, a*d+b*c, c*d
    return [x**i*y**j*z**(J-i-j) for i in range(J+1) for j in range(J+1-i)]

def main():
    ok = True
    for n, dim in ((1, 1), (2, 6), (3, 15)):
        # collect residues for the same turns but several spectator set-ups
        global rnd
        N = dim+4; rows = []
        dirs = None
        for rep in range(dim+3):
            st = random.Random(1000*n+rep); turn = random.Random(77)
            class Mix:                                       # spectators vary, turns repeat
                k = 0
                def uniform(self, lo, hi):
                    self.k += 1
                    return (st if self.k <= 24 else turn).uniform(lo, hi)
            rnd = Mix(); v = test(n, N); rows += [v["f+"], v["f-"], v["g"]]
        rows = [[x/max(abs(y) for y in r) for x in r] for r in rows]
        r, sv = rank(rows)
        print("level %d: rank of residues over %d turns = %d, allowed %d" % (n, N, r, dim)); ok &= r <= dim
        off = [row[:] for row in rows]; off[0][0] *= 1+mp.mpf(10)**-6
        rb, _ = rank(off); ok &= rb > r                      # planted error must raise the rank
        print("   planted error of one part in a million raises the rank to", rb)
    return ok

if __name__ == "__main__":
    print("PASS" if main() else "FAIL")
