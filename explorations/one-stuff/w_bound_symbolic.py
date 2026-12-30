"""W-BOUND, exact checks (sympy). D263, Claude Code agent.
(a) Einstein-aether: tensor strength minus half the vector sum equals frame dragging, weak and strong field.
    Inputs opened: Foster arXiv:0706.0704, eqs (23)-(26), (31), (34), (50)-(54).
(b) Khronometric gravity: equality.
(c) A rotating, screened body in quadratic DHOST/Horndeski with phi = t + pi(r): only f*R feels the rotation.
"""
import sympy as sp

print("(a) Einstein-aether")
c1, c3, c4, s1, s2 = sp.symbols('c1 c3 c4 s1 s2')
cp, cm, c14 = c1 + c3, c1 - c3, c1 + c4
K = 2*c1 - cp*cm
a1 = -8*(c3**2 + c1*c4)/K
GN = 2/(2 - c14)                      # unit: the action's G
GT = 1/(1 - cp)                       # residue of the spin-2 pole, eq (50)-(51)
V = 1/((1 - cp)*K)                    # static spin-1 exchange, eqs (52)-(53)
weak = GT - V*cp**2 - GN*(1 + a1/8)
print("  weak: G_T - (vector) - G_N(1+alpha1/8) =", sp.simplify(weak))
# strong field: spin-1 charge is c+ + (1-c+) s_A, sigma = s/(1-s). The transverse v1.v2 coefficient follows from the
# fields (23), (29) and the particle action: g_0i - sigma_2 u^i. Eq (34) prints + on the sigma1 sigma2 term.
S1, S2 = sp.symbols('sigma1 sigma2')
B, C = -(8 + a1)/2*(1 + cm/(2*c1)*S1), (8 + a1)/(4*c1)*(cm - (1 - cm)*S1)
form = lambda sign: -(8 + a1)/2*(1 + cm/(2*c1)*(S1 + S2) + sign*(1 - cm)/(2*c1)*S1*S2)
print("  from (23)+(29) minus (34) as printed:", sp.simplify(B - S2*C - form(1)), "| with minus sign:", sp.simplify(B - S2*C - form(-1)))
sg = lambda s: s/(1 - s)
Gab = GN*(1 - s1)*(1 - s2)
muAB = (1 + a1/8)*(1 + cm/(2*c1)*(sg(s1) + sg(s2)) - (1 - cm)/(2*c1)*sg(s1)*sg(s2))
q = lambda s: cp + (1 - cp)*s
print("  strong: G_T - V q1 q2 - G_AB mu_AB =", sp.simplify(GT - V*q(s1)*q(s2) - Gab*muAB))

print("(b) khronometric")
al, be = sp.symbols('alpha beta')
print("  z - (1+alpha1/8) =", sp.simplify((1 - al/2)/(1 - be) - (1 + 4*(al - 2*be)/(be - 1)/8)))

print("(c) rotating screened body, phi = t + pi(r)")
t, r, th, ph = sp.symbols('t r theta varphi', positive=True)
e = sp.symbols('e')
om, pi = sp.Function('omega')(r), sp.Function('pi')(r)
f = sp.Function('f')
x = [t, r, th, ph]
g = sp.Matrix([[-1 + e**2*r**2*sp.sin(th)**2*om**2, 0, 0, -e*r**2*sp.sin(th)**2*om], [0, 1, 0, 0],
               [0, 0, r**2, 0], [-e*r**2*sp.sin(th)**2*om, 0, 0, r**2*sp.sin(th)**2]])
gi = sp.simplify(g.inv())
Gam = [[[sp.simplify(sum(gi[a, d]*(sp.diff(g[d, b], x[c]) + sp.diff(g[d, c], x[b]) - sp.diff(g[b, c], x[d]))
        for d in range(4))/2) for c in range(4)] for b in range(4)] for a in range(4)]
def Ric(b, c):
    return sum(sp.diff(Gam[a][b][c], x[a]) - sp.diff(Gam[a][b][a], x[c])
               + sum(Gam[a][a][d]*Gam[d][b][c] - Gam[a][c][d]*Gam[d][b][a] for d in range(4)) for a in range(4))
R = sp.simplify(sum(gi[b, c]*Ric(b, c) for b in range(4) for c in range(4)))
dphi = [1, sp.diff(pi, r), 0, 0]
up = [sp.simplify(sum(gi[a, b]*dphi[b] for b in range(4))) for a in range(4)]
X = sp.simplify(sum(up[a]*dphi[a] for a in range(4)))
sq = r**2*sp.sin(th)
box = sp.simplify(sum(sp.diff(sq*up[a], x[a]) for a in range(4))/sq)
print("  R =", R)
print("  X =", X, "| box phi =", box, " (no omega in either)")
phiphi = [[sp.diff(dphi[a], x[b]) - sum(Gam[d][a][b]*dphi[d] for d in range(4)) for b in range(4)] for a in range(4)]
v = [sp.simplify(sum(up[a]*phiphi[a][b] for a in range(4))) for b in range(4)]
print("  phi^a phi_ab =", v, " (no omega): cubic, A3, A4, A5 terms cannot change frame dragging")
sq2 = sp.simplify(sum(gi[a, c]*gi[b, d]*phiphi[a][b]*phiphi[c][d] for a in range(4) for b in range(4)
                      for c in range(4) for d in range(4)))
print("  phi_ab phi^ab, omega part =", sp.simplify(sq2 - sq2.subs(e, 0)), " (absent when c_T = c)")
