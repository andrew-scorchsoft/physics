#!/usr/bin/env python3
"""Checks for TOWER.md (D431): the 2n-photon tower at four derivatives beyond F^2n.

Conventions: y = Im tau, a = 4 pi k y, D_w = 2i y d/dtau + w (twice Green-Gutperle's),
f = 2 pi alpha' F for a constant flux of the chirality the D(-1) couples to,
z = -f^2 (one soft photon pair gives z = -(4 pi^3/M^4)[56]^2 up to the polarisation phase).
"""
import itertools, math, cmath, random
import numpy as np, sympy as sp
ok = 0
def check(name, cond):
    global ok
    assert cond, name
    ok += 1; print("PASS", name)

t, tb, f2, z, k = sp.symbols('tau taubar f2 z k'); y = (t - tb)/(2*sp.I)
Y, a = sp.symbols('y a', positive=True)
def D(g, w): return 2*sp.I*y*sp.diff(g, t) + w*g
def tower(h, N):
    out = [h]
    for w in range(N): out.append(D(out[-1], w))
    return out

# 1. covariant derivatives resum to a shift of tau with taubar held fixed
q = sp.exp(2*sp.pi*sp.I*k*t); N = 6
tw = tower(q, N)
P = [sp.expand(sp.simplify(e/q).subs(t, tb + 2*sp.I*a/(4*sp.pi*k))) for e in tw]
ser = sp.series(sp.exp(-a*z/(1-z)), z, 0, N+1).removeO()
check("D^m q^k = m![z^m] exp(-a z/(1-z)) q^k, m<=6",
      all(sp.expand(P[m] - math.factorial(m)*ser.coeff(z, m)) == 0 for m in range(N+1)))
def pol(m): return sp.expand((-1)**m*math.factorial(m)*ser.coeff(z, m))
check("P_1=a, P_2=a^2-2a, P_3=a^3-6a^2+6a in z=-f^2",
      [pol(1), pol(2), pol(3)] == [a, a**2-2*a, a**3-6*a**2+6*a])
check("P_m is an associated Laguerre polynomial", all(sp.expand(
      pol(m) - (-1)**(m-1)*math.factorial(m-1)*a*sp.assoc_laguerre(m-1, 1, a)) == 0 for m in range(1, 7)))
check("neutral tree: D^m y = m! y", all(sp.simplify(e - math.factorial(m)*y) == 0 for m, e in enumerate(tower(y, 5))))
check("neutral loop: D^m log y = (m-1)!", all(sp.simplify(e - math.factorial(m)) == 0
      for m, e in enumerate(tower(sp.log(y), 5)[1:])))

# first-order lowering equation and its one free constant per level
def Db(g, w): return -2*sp.I*y*sp.diff(g, tb) - w*g
check("lowering: Dbar D^m q^k = -m(m-1) D^(m-1) q^k, same for the disk term y", all(
      sp.simplify(Db(s_[m], m) + m*(m-1)*s_[m-1]) == 0 for s_ in (tw, tower(y, N)) for m in range(1, N+1)))
check("homogeneous solution is y^m q^k: only the leading term is free", all(
      sp.simplify(Db(y**m*q, m)) == 0 for m in range(1, N+1)))

# 2. Green-Gutperle (6.13): h^(2,-2) charged part, their D = ours/2, h_k = -2 sigma_{-1}(k) q^k
check("matches GG (6.13): 4 pi y k - 8 pi^2 y^2 k^2", sp.expand(
      (-2*pol(2)/4).subs(a, 4*sp.pi*k*Y) - (4*sp.pi*Y*k - 8*sp.pi**2*Y**2*k**2)) == 0)

# 3. the same shift from the dissolved instanton's BPS mass
tp = (t + tb*f2)/(1 + f2)
check("shift gives the BPS action: i(tau'-tau) = 2 y f^2/(1+f^2)",
      sp.simplify(sp.I*(tp - t) - 2*y*f2/(1+f2)) == 0)
V = sp.symbols('V', positive=True); fl, d = sp.symbols('f delta', positive=True)
modsq = (V*(1+sp.I*fl)**2 + d)*(V*(1-sp.I*fl)**2 + d)          # |Z|^2, second eigenvalue
dE = (sp.diff(modsq, d)/(2*V*(1+fl**2))).subs(d, 0)
check("central charge gives mass y(1-f^2)/(1+f^2)", sp.simplify(dE - (1-fl**2)/(1+fl**2)) == 0)
# tau insertion at fixed quantised flux: f^2 = y F^2/M^4
c = sp.symbols('c')
v = sp.diff(tp.subs(f2, c*y), t).subs(c, f2/y)
check("disk one-point function d tau'/d tau = (1+f^2)^-2", sp.simplify(v - 1/(1+f2)**2) == 0)
check("two closed legs times fermion norm (1+f^2)^4 give prefactor 1", sp.simplify(v**2*(1+f2)**4 - 1) == 0)

# 4. leading normalisation from SWY: j^2/4a = 4 pi k y f^2
Fc = sp.symbols('F', positive=True)
gs = 16*sp.pi**sp.Rational(5, 2)/Y
j = 2*Fc*2**sp.Rational(-3, 2)*sp.pi**sp.Rational(-3, 4)*sp.sqrt(gs)
aw = 1/(2*(2*sp.pi)**3*Y)
fsq = (2*sp.pi)**2*(2*sp.pi/Y)*Fc**2
check("SWY Gaussian j^2/(4a) = 4 pi y f^2 (k=1)", sp.simplify(j**2/(4*aw) - 4*sp.pi*Y*fsq) == 0)
check("one pair: 4 pi k y * 4 pi^3 = 16 pi^4 k y", sp.simplify(4*sp.pi*Y*4*sp.pi**3 - 16*sp.pi**4*Y) == 0)

# 5. TREE: exact disk four-photon amplitude on the fluxed D3 versus the tower, all orders in flux
rng = np.random.default_rng(7)
s0 = np.eye(2, dtype=complex); sg = [np.array([[0,1],[1,0]],complex), np.array([[0,-1j],[1j,0]]), np.diag([1,-1]).astype(complex)]
sig = [1j*sg[0], 1j*sg[1], 1j*sg[2], s0]                       # Euclidean sigma^mu
vec = lambda K: np.array([np.trace(K@m.conj().T)/2 for m in sig])
eps = np.array([[0,1],[-1,0]], complex)
def tree_test():
    l = rng.normal(size=(4,2)) + 1j*rng.normal(size=(4,2)); lt = rng.normal(size=(4,2)) + 1j*rng.normal(size=(4,2))
    lt[2:] = -np.linalg.solve(l[2:].T, l[:2].T@lt[:2])
    ks = [vec(np.outer(l[i], lt[i])) for i in range(4)]
    assert np.allclose(sum(ks), 0) and all(abs(p@p) < 1e-9 for p in ks)
    an = lambda i,j: l[i]@eps@l[j]; sq = lambda i,j: lt[i]@eps@lt[j]
    fh = np.zeros((4,4)); fh[0,1] = fh[2,3] = 1; fh -= fh.T
    # which chirality is this?  pick orientation so that k_i f k_j = <ij> x symmetric(lt)
    M = np.array([[ks[i]@fh@ks[j]/an(i,j) if i!=j else 0 for j in range(4)] for i in range(4)])
    def solveS():
        rows, rhs = [], []
        for i in range(4):
            for j in range(4):
                if i!=j: rows.append([lt[i,0]*lt[j,0], lt[i,0]*lt[j,1]+lt[i,1]*lt[j,0], lt[i,1]*lt[j,1]]); rhs.append(M[i,j])
        x, *_ = np.linalg.lstsq(np.array(rows), np.array(rhs), rcond=None)
        return x, np.abs(np.array(rows)@x-np.array(rhs)).max()
    x, r = solveS()
    if r > 1e-8:
        fh[2,3], fh[3,2] = -1, 1
        M = np.array([[ks[i]@fh@ks[j]/an(i,j) if i!=j else 0 for j in range(4)] for i in range(4)])
        x, r = solveS()
    assert r < 1e-8
    S = np.array([[x[0],x[1]],[x[1],x[2]]])
    dot = lambda A,B: np.trace(A@eps@B.T@eps.T)            # J_i.J_j = [ij]^2 for upper tensors
    F = eps.T@S@eps                                         # raise indices
    J = [np.outer(p,p) for p in lt]
    assert np.isclose(dot(J[0],J[1]), sq(0,1)**2)
    F = F*cmath.sqrt(-2/dot(F,F))                           # F.F/2 = -1 at f=1
    vv = [dot(J[i],F) for i in range(4)]
    s,t_,u = [-2*ks[0]@ks[m] for m in (1,2,3)]
    X = an(0,1)**2/sq(2,3)**2
    pairs = [((0,1),(2,3)),((0,2),(1,3)),((0,3),(1,2))]
    Pp = X*sum(sq(*p)**2*sq(*r)**2 for p,r in pairs)
    R = X*sum(sq(*p)**2*vv[r[0]]*vv[r[1]] + sq(*r)**2*vv[p[0]]*vv[p[1]] for p,r in pairs)
    Vv = X*vv[0]*vv[1]*vv[2]*vv[3]
    # orderings (1 2 3 4): poles s=s12, t=s23=s14 ; etc.  t_=s13, u=s14
    kk = lambda i,j: ks[i]@fh@ks[j]
    ords = [((0,1,2,3), s, u), ((0,2,1,3), t_, u), ((0,1,3,2), s, t_)]
    ph = lambda o: kk(o[0],o[1]) + kk(o[2],o[3])
    sig2 = s*s+t_*t_+u*u
    x2 = sum(ph(o)**2/(p*w) for o,p,w in ords)
    Yy = sum(ph(o)**2 for o,p,w in ords); Zz = sum(ph(o)**4/(p*w) for o,p,w in ords)
    sc = abs(sig2)
    return abs(Pp-sig2)/sc, abs(x2-1), abs(2*Pp+R+4*Yy)/sc, abs(Pp+R+2*Vv+2*Zz)/sc
res = np.array([tree_test() for _ in range(20)]).max(axis=0)
print("   residuals", res)
check("disk: [12]^2[34]^2 sum equals s^2+t^2+u^2", res[0] < 1e-7)
check("disk: F^4 is unchanged by flux, all orders (no F^2n MHV contact)", res[1] < 1e-7)
check("disk: six-photon D4F6 coefficient = 1! y", res[2] < 1e-7)
check("disk: eight-photon and all higher, (n-2)! y", res[3] < 1e-7)
# the D4 term of the disk function used above
S_, T_ = sp.symbols('s t'); e = sp.symbols('e')
def B(p, w): return sp.series(sp.exp(sum(sp.zeta(n)/n*e**n*(p**n+w**n-(p+w)**n) for n in (2,3,4))), e, 0, 5).removeO()
U_ = -S_-T_
tot = sum(sp.expand(B(p,w)).coeff(e,4)/(p*w) for p,w in ((S_,T_),(S_,U_),(T_,U_)))
check("disk constant -pi^4/48 (s^2+t^2+u^2)", sp.simplify(tot + sp.pi**4/48*(S_**2+T_**2+U_**2)) == 0)

# 6. LOOP: Elvang et al 2006.08928 (5.12),(5.13) versus D^m(-log y)
g = sp.Rational(1, 2)          # their 1/Lambda^4 in units of the D3 tension, from L4=(S^2+P^2)/2
for n in range(3, 9):
    their = sp.Rational((-1)**(n+1), 2**n*(n-1)*(n-2))*math.factorial(n-1)*2**(n-1)   # per pairing, in [..]^2/Lambda^4
    unit = -1                                                                       # z = -[..]^2/Lambda^4 per pair
    mine = -sp.Rational(1, 2)*math.factorial(n-3)*unit**(n-2)                       # 1/2 from (5.12)
    assert their == mine, n
check("one-loop MUV rational terms = (1/2) D^(n-2)(-log y), n=3..8", True)
# tree slope against the same normalisation: pi y/3 to one unit of log
ratio = sp.pi**2/24*(1/(8*sp.pi**3))/(g/(32*sp.pi**2))
check("disk slope : open log = pi y/3 : 1", sp.simplify(ratio - sp.pi/3) == 0)

# 7. modularity of the whole coefficient, n=3,4,5, and of a wrong candidate
def sm1(n): return sum(1/d for d in range(1, n+1) if n % d == 0)
def fm(m, tt, drop=False):
    yy = tt.imag; out = math.pi*yy/3*math.factorial(m) - math.factorial(m-1)
    for kk in range(1, 60):
        aa = 4*math.pi*kk*yy
        p = aa**m if drop else float(sum(c*aa**i for i, c in enumerate(reversed(cf[m]))))
        out += 2*sm1(kk)*(-1)**m*p*cmath.exp(2j*math.pi*kk*tt)
    return out
cf = {m: [int(c) for c in sp.Poly(pol(m), a).all_coeffs()] for m in (1,2,3)}
tt = 0.23+0.9j; 
def defect(m, drop=False):
    st = -1/tt; fac = (tt/tt.conjugate())**m
    return abs(fm(m, st, drop) - fac*fm(m, tt, drop))/abs(fm(m, tt, drop))
print("   modular defects", [defect(m) for m in (1,2,3)], "without corrections", defect(2, True), defect(3, True))
check("f_3,f_4,f_5 have weight (m,-m)", max(defect(m) for m in (1,2,3)) < 1e-9)
check("dropping the 1/y corrections breaks S-duality at n=4,5", min(defect(2, True), defect(3, True)) > 1e-3)

# 8. table
for m, nm in ((1, "six"), (2, "eight"), (3, "ten")):
    for kk in (1,2,3):
        s1 = sp.Rational(sum(sp.divisors(kk)), kk)
        print(f"   {nm}-photon k={kk}: 4pi^4 * ", sp.factor(sp.expand(s1*pol(m).subs(a, 4*kk*sp.Symbol('pi_y')))))
print(ok, "checks passed")
