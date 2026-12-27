"""Three-graviton double-residue test (condition of 2211.09151, eq. dblmom) on tree
amplitudes, all helicity choices for legs 1,2,3. Exact fractions; the two limits are
taken with eps = 1e-60 << delta = 1e-30, so residues are good to about 1e-29."""
from fractions import Fraction as F
import random
from trees import *
EPS, DEL = F(1, 10**60), F(1, 10**30)
SMALL = 1e-24
random.seed(7)

def data(n):
    z = [F(random.randint(-99, 99), random.randint(2, 30)) for _ in range(n)]
    lt = [(F(random.randint(1, 40)), F(random.randint(-40, 41), 3)) for _ in range(n-2)]
    return z, lt
def amp(z, lt, h): return graviton(*complete(z, lt), h)
def add(*v): return tuple(map(sum, zip(*v)))
def zstar(z2, z3, lt):
    a, b, c = sq(lt[0], lt[1]), sq(lt[0], lt[2]), sq(lt[1], lt[2])
    # (z2-z1)a + (z3-z1)b + (z3-z2)c = 0, i.e. s123 = 0
    return (z2*a + z3*b + (z3-z2)*c)/(a + b)

def nested(f, z3, lt):
    """f(z1,z2) -> the three ordered double residues and the s123 one."""
    r1 = EPS*DEL*f(z3+DEL+EPS, z3+DEL)       # z1->z2 then z2->z3
    r2 = EPS*DEL*f(z3+DEL, z3+EPS)           # z2->z3 then z1->z3
    r3 = EPS*DEL*f(z3+EPS, z3+DEL)           # z1->z3 then z2->z3
    r4 = EPS*DEL*f(zstar(z3+DEL, z3, lt)+EPS, z3+DEL)  # z1->z* then z2->z3
    return r1, r2, r3, r4

def report(tag, r, scale):
    s = r[0]-r[1]+r[2]
    v = [float(x/scale) for x in (*r[:3], s, r[3])]
    v = [0.0 if abs(x) < SMALL else x for x in v]
    print(f"{tag:26s} terms {v[0]:+.6f} {v[1]:+.6f} {v[2]:+.6f}  sum {v[3]:+.6f}  s123 {v[4]:+.6f}")
    return v

def run(n, rest, hels):
    z, lt = data(n); L3 = lt[:3]; b = [sq(L3[0], L3[1]), sq(L3[1], L3[2]), sq(L3[0], L3[2])]
    P = add(*L3)
    for h in hels:
        f = lambda z1, z2: amp([z1, z2]+z[2:], lt, h+rest)
        r = nested(f, z[2], L3)
        plus = h.count(1)
        hP = {3: 1, 2: -1}.get(plus)
        if hP:
            A = amp(z[2:], [P]+lt[3:], (hP,)+rest)
            t1 = b[0]*(b[2]+b[1])*A          # [12][1+2,3]
            t2 = b[1]*(b[0]+b[2])*A          # [23][1,2+3]
            t3 = b[2]*(-b[0]+b[1])*A         # [13][2,1+3]
            pred = (t1, t2, t3)
        scale = pred[0] if hP else 1
        report(f"n={n} {h}|{rest}", r, scale)
        if hP:
            c = [float(r[k]/pred[k]) for k in range(3)]
            print(" "*27+"ratio to [..][..]A_{n-2}: %.12f %.12f %.12f" % tuple(c))

hs = [(1,1,1), (1,1,-1), (1,-1,1), (-1,1,1)]
if __name__ == "__main__":
    print("-- 6 points"); run(6, (-1,-1,1), [(1,1,1)]); run(6, (-1,1,1), hs[1:]+[(1,-1,-1), (-1,1,-1), (-1,-1,-1)])
    print("-- 7 points, NMHV"); run(7, (-1,-1,-1,1), [(1,1,1)]); run(7, (-1,-1,1,1), hs[1:]); run(7, (-1,1,1,1), [(1,-1,-1), (-1,-1,1)])
    print("-- control: massless phi^3 (known to fail)")
    z, lt = data(6)
    def phi3(z1, z2):
        lam, l = complete([z1, z2]+z[2:], lt)
        s = lambda i, j: ang(lam[i], lam[j])*sq(l[i], l[j])
        a, b, c = s(0,1), s(0,2), s(1,2)
        return (1/a+1/b+1/c)/(a+b+c)
    r = nested(phi3, z[2], lt[:3]); report("phi^3", r, r[0])
