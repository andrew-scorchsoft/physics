"""D268 route K. Symbolic checks behind K-KILL.md (sympy, a few seconds).

1. Linear scalar sector of L = (M^2/2) sqrt(h) N [K_ij K^ij - L K^2 + R + al a_i a^i] with an outside source whose
   energy flux S need not equal its momentum density J. Spatial coordinate symmetry is kept: dJ_i/dt + d_j T_ij = 0.
2. The leftover bracket of the Hamiltonian constraint for matter of top speed c.
3. Free fall and clock tilt for a point particle of top speed c.
4. Rough numbers.
"""
import sympy as sp

print("1. LINEAR SECTOR")
w, k, M, L, al = sp.symbols('omega k M L alpha', real=True)
s, j, T = sp.symbols('s j T')           # s = div S, j = div J, T = T_ii ; energy conservation: -i w rho = -s
rho = s/(sp.I*w)
f, B, p = sp.symbols('phi B psi')       # N = 1+phi, N_i = d_i B, h_ij = (1-2 psi) delta_ij
fb, Bb, pb = sp.symbols('phib Bb psib')  # independent conjugates; bilinear form, vary with respect to them
rb, jb, Tb = sp.symbols('rb jb Tb')
dt, dtb, lap = -sp.I*w, sp.I*w, -k**2
def sym(X, Xb, Y, Yb): return (X*Yb + Xb*Y)/2
pd, pdb = dt*p, dtb*pb
LB, LBb = lap*B, lap*Bb
S = M**2/2*(3*pd*pdb + 2*sym(pd, pdb, LB, LBb) + LB*LBb - L*(3*pd+LB)*(3*pdb+LBb)
            - 2*lap*p*pb + 4*lap*sym(f, fb, p, pb) + al*k**2*f*fb)
S += -sym(f, fb, rho, rb) - sym(B, Bb, j, jb) - sym(p, pb, T, Tb)
eqs = [sp.expand(2*sp.diff(S, x)) for x in (fb, Bb, pb)]
sol = sp.solve(eqs, [f, B, p], dict=True)[0]
det = sp.factor(sp.Matrix([[sp.diff(e, x) for x in (f, B, p)] for e in eqs]).det())
print(" determinant, general L, alpha :", det)
print("   L = 1/3                     :", sp.factor(det.subs(L, sp.Rational(1, 3))))
print("   L = 1, alpha = 0            :", sp.simplify(det.subs({L: 1, al: 0})), "(degenerate: the source must obey a condition)")

g = [sp.expand(e.subs({L: 1, al: 0})) for e in eqs]
print("   L=1, al=0: psi from energy eq:", sp.solve(g[0], p)[0], "; psi from momentum eq:", sp.solve(g[1], p)[0])
print("   so consistency needs s - j  =", sp.simplify(sp.solve(sp.Eq(sp.solve(g[0], p)[0], sp.solve(g[1], p)[0]), s)[0] - j))

third = {L: sp.Rational(1, 3), al: 0}
s3 = {x: sp.simplify(sol[x].subs(third)) for x in (f, B, p)}
print(" two-mode theory (L=1/3, alpha=0), any s, j:")
for x in s3: print("   ", x, "=", sp.factor(s3[x]))
nu = sp.simplify((-3*dt*s3[p] - lap*s3[B]))
print("    trace of K (would be 0 in GR with this slicing) =", sp.factor(nu))
print("    static limit: lap psi*M^2*2/rho =", sp.simplify(2*M**2*lap*s3[p]/rho), "(Newton: 1)")
# time-shift-invariant potential felt by a species that follows the metric
Phi = s3[f] + dt*s3[B]*(-1); Phi2 = s3[f] + dt*s3[B]
print("    phi - dB/dt =", sp.factor(sp.simplify(Phi)), "\n    phi + dB/dt =", sp.factor(sp.simplify(Phi2)))

# exchange energy: evaluate action on solution, isolate square of mismatch m = s - j
m, mb, sb = sp.symbols('m mb sb')
def onshell(sub):
    a = {x: sol[x].subs(sub) for x in (f, B, p)}
    return sp.simplify(-(a[f]*rb + a[B]*jb + a[p]*Tb)/2)
gen = onshell({}).subs({s: j + m})
gen = gen.subs({rb: -(jb+mb)/(sp.I*w)})
mm = sp.factor(sp.simplify(sp.diff(gen, m, mb)))
print(" coefficient of (s-j)^2 in the exchange action:", mm)
e = sp.symbols('e')
print("   small L-1 = e*x, alpha = e*y, leading term  :", sp.factor(sp.limit(e*mm.subs({L: 1+e*sp.Symbol('x'), al: e*sp.Symbol('y')}), e, 0)), "/ e")

print("\n2. CONSTRAINT BRACKET, scalar matter of top speed c on any 3-metric (one coordinate shown)")
x = sp.symbols('x'); c = sp.symbols('c', positive=True)
q, P, n1, n2, sh, hx = [sp.Function(a)(x) for a in ('q', 'P', 'n1', 'n2', 'sh', 'hx')]
V = sp.Function('V')
def dq(n): return -sp.diff(c*n*sh*hx*sp.diff(q, x), x) + c*n*sh*sp.diff(V(q), q)
def dP(n): return c*n*P/sh
br = dq(n1)*dP(n2) - dP(n1)*dq(n2)
target = c**2*hx*(n1*sp.diff(n2, x) - n2*sp.diff(n1, x))*P*sp.diff(q, x)
flux = c**2*hx*P*sp.diff(q, x)
d = sp.simplify(sp.expand((br - target).doit()))
print("   {H[n1],H[n2]} - c^2 int (n1 dn2 - n2 dn1) h^xx P dq =", d, "(zero: the bracket carries c^2 times the momentum density)")

print("\n3. POINT PARTICLE of top speed c")
v, mass, U, gam = sp.symbols('v m U gamma', positive=True)
Lp = -mass*c*sp.sqrt(c**2*(1+U)**2 - v**2)
print("   L to order v^2, U :", sp.expand(sp.series(sp.series(Lp, v, 0, 3).removeO(), U, 0, 2).removeO().subs(v**2*U, 0)))
print("   rest energy times U is m c^2 U, inertia is m: acceleration = c^2 * (universal value)")
tilt = -mass*c*sp.sqrt(c**2 - v**2)/sp.sqrt(1-v**2)
print("   L per unit proper time, clock tilted by v:", sp.simplify(sp.series(tilt, v, 0, 4).removeO()), " = -m c^2 - (1/2) m (c^2-1) v^2")

print("\n4. NUMBERS")
import math
GN, hbar, cc = 6.674e-11, 1.0546e-34, 2.998e8
Mred = 2.435e18  # GeV
for dl in (1e-10, 1e-15, 1e-20):
    for kap in (1/(16*math.pi**2), 1e-6):
        a = kap*dl**2
        G = math.sqrt(8*math.pi*GN*5500*dl/a)
        print(f"   delta={dl:.0e} loop factor={kap:.1e}: alpha~{a:.1e}  clock strongly coupled above {Mred*math.sqrt(a):.1e} GeV;"
              f"  wrong-sign growth rate in rock {G:.1e}/s, wavelengths over {2*math.pi*cc/G:.1e} m")
