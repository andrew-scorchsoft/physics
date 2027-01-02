#!/usr/bin/env python3
"""Independent referee checks for TOWER.md (D431). Shares no code with check_tower.py.

Run: python -B check_referee_tower.py      (about 15 s; numpy and sympy)
"""
import itertools, math
import numpy as np, sympy as sp

count = 0
def check(name, cond):
    global count
    assert bool(cond), name
    count += 1; print("PASS", name)
rng = np.random.default_rng(20270102)
cn = lambda *s: rng.normal(size=s) + 1j*rng.normal(size=s)
br = lambda a, b: a[0]*b[1] - a[1]*b[0]

def pairings(L):
    if not L: yield []; return
    for m in range(1, len(L)):
        for r in pairings(L[1:m]+L[m+1:]): yield [(L[0], L[m])]+r
def S(lt): return sum(np.prod([br(lt[a], lt[b])**2 for a, b in p]) for p in pairings(list(range(len(lt)))))

# ---- 1. leading term from SWY (3.9): radial integral, sphere average, coupling --------------------
y, k, n, F = sp.symbols('y k n F', positive=True); pi = sp.pi
b = 1/(16*pi**3*y)                                   # alpha'^2 g_YM^2/2 from (2.24), alpha'=1
rad = lambda N: sp.gamma(N+sp.Rational(3, 2))/(2*b**(N+sp.Rational(3, 2)))   # W^2 dW W^{2N} e^{-b W^2}
pair = lambda N: sp.simplify(sp.gammasimp(rad(N+1)/rad(N))/(2*N+3))          # one more pair, /(2N+3) from sphere
check("each extra pair costs 1/(2b) for every N, so the leading tower is Gaussian",
      sp.simplify(pair(n) - 1/(2*b)) == 0)
# g_s from (A.32) with C=pi^3 y at p=-1: C = pi^{3/2}(2pi)^4/g_s
gs = pi**sp.Rational(3, 2)*(2*pi)**4/(pi**3*y)
cplus2 = gs/(8*pi**sp.Rational(3, 2))                # square of (3.7)
# e_mu k_nu wbar sigmabar^{mu nu} w = v.W with v^c = eta^c_{mn} F_{mn}/2, so v1.v2 = F1.F2 = [12]^2 (magnitude)
step = sp.simplify(cplus2/(2*b)) * y                 # alpha'^2 = y/M^4
check("charge one: pair factor is 16 pi^4 y [ab]^2/M^4 = (4 pi^3)(4 pi y)", sp.simplify(step - 16*pi**4*y) == 0)
# DBI gives the meaning of 4 pi^3: |A_4(--++)| = <>^2[]^2/(2T), T = M^4/(2 pi)^3
check("4 pi^3/M^4 = 1/(2T), i.e. u = f^2 for a self-dual flux with f f^T = f^2",
      (2*pi)**3/2 == 4*pi**3)

# ---- 2. lowering equation solved directly at n=3 and n=4 ------------------------------------------
t, tb = sp.symbols('t tb'); Y = (t-tb)/(2*sp.I); a = 4*pi*k*Y; q = sp.exp(2*pi*sp.I*k*t)
low = lambda g, w: sp.simplify(-2*sp.I*Y*sp.diff(g, tb) - w*g)
r1, r2, r3, c = sp.symbols('r1 r2 r3 c')
check("n=3: Dbar f = c f_2 fixes f_3 = (r a - c) q for constant c",
      sp.simplify(low((r1*a - c)*q, 1) - c*q) == 0)
check("n=3: c=0 is needed for 'no correction'; c comes only from the disk (Dbar y = 0)", low(Y, 1) == 0)
check("n=4: Dbar f_4 = -2 f_3 gives a^2-2a (sign-alternating tower: a^2-2a paired with -a)",
      sp.simplify(low((a**2-2*a)*q, 2) - (-2)*(-a*q)) == 0)
check("n=3: with a half power, f=(a + r sqrt(a)) q, Dbar f is nonzero",
      sp.simplify(low(sp.sqrt(a)*q, 1)/(sp.sqrt(a)*q) + sp.Rational(1, 2)) == 0)
check("neutral n=3: Dbar(constant) != 0, a holomorphic anomaly like E_2-hat", low(sp.Integer(1), 1) == -1)
# full n=3 function: D E_0 = -(pi y/6) E2hat ; y-independent charged/disk ratio
E0k = sp.Function('s')(k)
ratio = sp.simplify((-a/(2*sp.I*Y*sp.diff(pi*Y/6, t))))
check("six photons: charged/disk ratio is -24 k sigma_{-1}(k) q^k, y-independent", sp.simplify(ratio + 24*k) == 0)

# Green-Gutperle (6.10) and (6.13) as printed, versus their own D_1 acting on their own h^(1,-1)
E2h = sp.Function('E2h')(t); E4 = sp.Symbol('E4')
h1z = -pi*y/6 + sp.Rational(1, 2); D1 = lambda h: y*sp.diff(h, y)/2 + h/2      # zero modes: i y d_tau = (y/2) d_y
check("GG: D_1 h^(1,-1) has zero mode -pi y/6 + 1/4, as (6.13) prints", sp.expand(D1(h1z) - (-pi*y/6 + sp.Rational(1, 4))) == 0)
zm = sp.expand(y**2*(1 - (1-3/(pi*y))**2))             # zero mode of tau2^2 (E4 - E2hat^2)
check("GG (6.10) needs prefactor -pi^2/36, not the printed -pi/36", sp.expand(-pi**2/36*zm - D1(h1z)) == 0)
N_ = sp.Symbol('N', positive=True); Yq = (t-tb)/(2*sp.I); qN = sp.exp(2*pi*sp.I*N_*t)
ch = sp.simplify((sp.I*Yq*sp.diff(4*pi*Yq*qN, t) + 2*pi*Yq*qN)/qN - (4*pi*Yq - 8*pi**2*N_*Yq**2))
check("GG (6.13) needs -8 pi^2 tau2^2 m N, not the printed -8 pi tau2^2 m N", ch == 0)

# ---- 3. disk in a self-dual flux, own kinematics ---------------------------------------------------
def disk():
    l, lt = cn(4, 2), cn(4, 2)
    d = br(l[2], l[3])
    lt[2] = -(br(l[0], l[3])*lt[0] + br(l[1], l[3])*lt[1])/d
    lt[3] = (br(l[0], l[2])*lt[0] + br(l[1], l[2])*lt[1])/d
    assert np.allclose(np.einsum('ia,ib->ab', l, lt), 0)
    N = cn(2, 2); N = N + N.T                           # flux bispinor; k_i f k_j = <ij>/2 N(i,j)
    nn = lambda i, j: lt[i]@N@lt[j]
    # (f^2)_{mu nu} = -f^2 delta  <=>  N eps N eps = -f^2 ; contraction normalised on lt lt by [ij]^2
    f2 = (N[0, 0]*N[1, 1]-N[0, 1]**2)                   # det N = f^2
    sc = lambda i, j: br(l[i], l[j])*br(lt[i], lt[j])   # = 2 k_i.k_j
    X = lambda i, j, m, r: (br(l[i], l[j])*nn(i, j) + br(l[m], l[r])*nn(m, r))/2
    s, tt, u = sc(0, 1), sc(1, 2), sc(0, 2)
    O = [((0, 1, 2, 3), s, tt), ((1, 0, 2, 3), s, u), ((0, 2, 1, 3), u, tt)]
    S4 = S(lt); pref = br(l[0], l[1])**2/br(lt[2], lt[3])**2
    sing = sum(pref*br(lt[i], lt[j])**2*nn(m, m)*nn(r, r) for i, j, m, r in
               [(0,1,2,3),(2,3,0,1),(0,2,1,3),(1,3,0,2),(0,3,1,2),(1,2,0,3)])
    quad = pref*nn(0, 0)*nn(1, 1)*nn(2, 2)*nn(3, 3); S4 *= pref
    x2 = sum(X(*o)**2 for o, _, _ in O); x4 = sum(X(*o)**4/(p*w) for o, p, w in O); x0 = sum(X(*o)**2/(p*w) for o, p, w in O)
    sig = s*s+tt*tt+u*u
    # predicted numerator of 1/(1+u)^3:  (1+u)^2 S - (1+u) e sing + 2 e^2 quad,  e = sign/normalisation
    return sig/S4, x0/f2, (-4*x2 - 2*f2*S4)/sing, (-2*x4 - f2**2*S4, f2*sing, quad)
R = [disk() for _ in range(12)]
check("disk: sum over pairings is s^2+t^2+u^2", all(abs(r[0]-1) < 1e-7 for r in R))
x0 = [r[1] for r in R]
check("disk: order F^4 term proportional to f^2, as DBI helicity conservation needs", max(abs(v-x0[0]) for v in x0) < 1e-7)
print("   order-F^4 coefficient", np.round(x0[0], 6), " six-photon tensor coefficient", np.round(R[0][2], 6))
e = R[0][2]
check("disk: six-photon structure (both contractions) is one constant", max(abs(r[2]-e) for r in R) < 1e-6)
check("disk: eight photons and all higher fixed by the same constant",
      max(abs(r[3][0] - e*r[3][1] - 2*e*e*r[3][2])/abs(r[3][0]) for r in R) < 1e-6)
check("disk: that constant is -1 times the Gaussian contraction up to phase (|e|=1)", abs(abs(e)-1) < 1e-7)

# ---- 4. D-terms that can carry a soft taubar leg ----------------------------------------------------
# polynomials in Grassmann variables: dict bitmask -> coefficient; ordering by bit index
def mul(A, B):
    out = {}
    for x, cx in A.items():
        for z, cz in B.items():
            if x & z: continue
            sgn = 0; m = x >> 1
            while m: sgn += bin(m & z).count('1'); m >>= 1
            out[x|z] = out.get(x|z, 0) + (-1)**sgn*cx*cz
    return out
def der(A, vec):                                     # sum_g vec[g] d/dg
    out = {}
    for x, cx in A.items():
        for g, v in vec.items():
            if x >> g & 1:
                m = x ^ (1 << g); out[m] = out.get(m, 0) + cx*v*(-1)**bin(x & ((1 << g)-1)).count('1')
    return out
def add(A, B, f=1):
    for m, v in B.items(): A[m] = A.get(m, 0) + f*v
    return A
def perm_sign(p):
    return (-1)**sum(p[i] > p[j] for i in range(len(p)) for j in range(i+1, len(p)))
th = lambda i, I: 4*i+I
def dot6(i, j):                                     # eps_{IJKL} th_i^I th_i^J th_j^K th_j^L
    out = {}
    for p in itertools.permutations(range(4)):
        t1 = mul(mul({1 << th(i, p[0]): 1}, {1 << th(i, p[1]): 1}), mul({1 << th(j, p[2]): 1}, {1 << th(j, p[3]): 1}))
        add(out, t1, perm_sign(p))
    return {m: v for m, v in out.items() if v}

def qbar8(G, lt, rt=None, off=None):
    for I in range(4):
        for d in range(2):
            v = {th(i, I): lt[i][d] for i in range(len(lt))}
            if rt is not None: v.update({off+4*r+I: rt[r][d] for r in range(2)})
            G = der(G, v)
    return G
vals = []
for _ in range(4):
    lt = cn(4, 2); G = {}
    for (i, j), (m, r) in pairings([0, 1, 2, 3]): add(G, mul(dot6(i, j), dot6(m, r)))
    vals.append(qbar8(G, lt)[0]/S(lt))
check("n=2: int d^16theta g (phi.phi)^2 gives the taubar D^4F^4 structure, nonzero",
      abs(vals[0]) > 1 and np.allclose(vals, vals[0]))
L = cn(6, 2)
tot = sum(br(L[i], L[j])**2*S(np.delete(L, [i, j], 0)) for i in range(6) for j in range(i+1, 6))
check("n=3: times [56]^2, symmetrised, it is 3 x the six-photon structure: a D-term exists", np.isclose(tot/S(L), 3))

# n=3 D-term, one scalar sent soft with c.p_perp = 0: five open legs + one taubar leg, on the support of Q
def soft3():
    l, lt = cn(5, 2), cn(5, 2)
    rt = -np.einsum('ia,ib->ab', l, lt)               # bulk p = sum_r e_r rt_r, unrestricted mass
    G = {}
    for p in itertools.combinations(range(5), 2):     # the two W's
        rest = [x for x in range(5) if x not in p]
        for a0 in rest:
            b0, c0 = [x for x in rest if x != a0]
            cphi = mul({1 << th(a0, 0): 1}, {1 << th(a0, 1): 1})
            add(G, mul(cphi, dot6(b0, c0)), br(lt[p[0]], lt[p[1]])**2)
    eta8 = {sum(1 << (20+j) for j in range(8)): 1}
    P = qbar8(mul(G, eta8), lt, rt, 20)
    # eliminate eta_{rI} = -sum_i l_i^r th_{iI}; keep only the component with legs 3,4 theta-free to save time
    out = {}
    for m, v in P.items():
        term = {0: v}
        for g in range(28):
            if m >> g & 1:
                if g < 20: fac = {1 << g: 1} if g//4 < 3 else {}
                else: fac = {1 << th(i, (g-20) % 4): -l[i][(g-20)//4] for i in range(3)}
                term = mul(term, fac)
                if not term: break
        add(out, term)
    return max(abs(v) for v in out.values()), max(abs(v) for v in P.values())
big, scale = soft3(); print("   n=3 soft-scalar remainder", big, "scale", scale)
check("n=3: this D-term violates broken translations (remainder nonzero for c.p_perp=0)", big > 1e-6*scale)

# n=4: int d^16theta g(tau,taubar) Lambdabar^8, all eight components (alphadot,I)
def lam8(lt):
    tot = 0
    for p in itertools.permutations(range(8)):        # leg p[2I+d] sits in box (d,I); theta reordering and Qbar signs cancel
        tot += np.prod([br(lt[p[2*I]], lt[p[2*I+1]])*lt[p[2*I]][0]*lt[p[2*I+1]][1] for I in range(4)])
    return tot
v8 = [lam8(L)/S(L) for L in (cn(8, 2), cn(8, 2))]
print("   Lambda^8 / S_8 =", np.round(v8, 6))
check("n=4: int d^16theta g Lambdabar^8 gives exactly the eight-photon structure, nonzero", abs(v8[0]) > 1 and np.isclose(*v8))
def tilt4():                                         # coefficient of d/d eta_{r1} eta^8 in the order-k term
    lt, rt = cn(7, 2), cn(2, 2); v = np.zeros(2, complex)
    for p in itertools.permutations(range(7)):
        w = np.prod([br(lt[p[2*I]], lt[p[2*I+1]])*lt[p[2*I]][0]*lt[p[2*I+1]][1] for I in range(3)])
        for r in range(2): v[r] += w*lt[p[6]][1]*br(lt[p[6]], rt[r])
    return np.abs(v)
t4 = tilt4(); print("   order-k remainder", t4)
check("n=4: but the order-k (tilt) term is nonzero, so the rotation soft theorem is needed to exclude it", t4.min() > 1e-6)
check("dimension count: shift-inert Lambdabar^{2n} fits (3n <= 4n-4) only from n=4", [3*m <= 4*m-4 for m in (2, 3, 4)] == [False, False, True])

# ---- 5. half-order at six photons in the microscopic class y_N=(p0+N p1+N^2 p2)/(N+1) ---------------
p0, p1, p2 = sp.symbols('p0 p1 p2'); yN = lambda N: (p0+N*p1+N**2*p2)/(N+1)
check("six-photon half-order = (y0 - 6 y1 + 9 y2)/4: a new combination, fixed by the lower three rows",
      sp.simplify(yN(3) - (yN(0)-6*yN(1)+9*yN(2))/4) == 0)
check("so with R^2 and D^2RF^2 protected, c_half(6) = (9/4) c_half(4) in units m_N",
      sp.simplify(yN(3).subs(sp.solve([yN(0), yN(1)], [p0, p1])) - sp.Rational(9, 4)*yN(2).subs(sp.solve([yN(0), yN(1)], [p0, p1]))) == 0)

# ---- 6. one-loop normalisation, Elvang et al (5.12),(5.13), in the same units ------------------------
unit = 4*pi**3                                       # their tree <>^2[]^2/Lambda^4 (kappa=1 from the s-cut) = 4 pi^3/M^4
check("open loop log: pi^4 x (1/2)(-log s), same pi^4 as the disk pi^4 (pi y/6)", unit**2*sp.Rational(1, 2)/(16*pi**2) == pi**4/2)
per = lambda m: sp.Rational(1, 2**m*(m-1)*(m-2))*sp.factorial(m-1)*2**(m-1)
check("six-photon open-loop constant is pi^4 (4 pi^3)/2 per pairing in magnitude = D(-log y /2)",
      unit**3*per(3)/(16*pi**2) == pi**4*unit/2)
# what the string needs: nonanalytic -1/2 log(alpha' s), alpha' = sqrt(y)/M^2, supplies only half of -1/2 log y
check("the open logarithm alone supplies -(1/4) log y; the other half must come from elsewhere",
      sp.simplify(-sp.Rational(1, 2)*sp.log(sp.sqrt(y)) + sp.log(y)/4) == 0)
print(count, "checks passed")
