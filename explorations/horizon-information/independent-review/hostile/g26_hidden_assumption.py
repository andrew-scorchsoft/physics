"""Checks behind G26-hidden-assumption.md. Runs in a few seconds."""
import numpy as np, sympy as sp
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq

# 1. One regular chart (lam,u) for every sign of S. n = d/du is future, k.n = -1.
l, u, th, ph, L = sp.symbols('lambda u theta phi Lambda')
R = sp.Function('R')(l)
q = sp.Function('q')(l)          # q = 0 is null dust; q = 4 pi R^2 T_kn for string dust
Sf = sp.Function('S')(l)
h = 1 - L*R**2
def on(e):                       # impose S' = h - 2q
    for _ in range(2):
        e = e.subs(sp.diff(Sf, l, 2), sp.diff(h-2*q, l)).subs(sp.diff(Sf, l), h-2*q)
    return e
Rp = R.diff(l)
r = R - Sf*u/(2*R)
M = (R - L*R**3/3 - Sf*Rp)/2     # horizon mass
mm = M + q*(r-R)                 # Misner-Sharp mass, linear in r
f = 1 - 2*mm/r - L*r**2/3
vp = 2*R/Sf
G = sp.factor(sp.simplify(on(-f*vp**2 + 2*vp*sp.diff(r, l))))
num, den = sp.fraction(sp.together(G))
print("g_{lam lam} denominator:", sp.factor(den), "| at u=0:", sp.simplify(G.subs(u, 0)))
assert den.subs(Sf, 0) != 0      # smooth through S=0 while r>0

def einstein(g, x):
    gi = g.inv(); n = 4
    Ga = [[[sum(gi[a, d]*(g[d, b].diff(x[c])+g[d, c].diff(x[b])-g[b, c].diff(x[d])) for d in range(n))/2
            for c in range(n)] for b in range(n)] for a in range(n)]
    Ri = sp.zeros(n)
    for b in range(n):
        for c in range(b, n):
            Ri[b, c] = Ri[c, b] = sum(Ga[a][b][c].diff(x[a]) - Ga[a][b][a].diff(x[c])
              + sum(Ga[a][a][d]*Ga[d][b][c]-Ga[a][c][d]*Ga[d][b][a] for d in range(n)) for a in range(n))
    s = sum(gi[a, b]*Ri[a, b] for a in range(n) for b in range(n))
    return Ri - g*s/2 + L*g
r2 = r**2
g = sp.Matrix([[G, -1, 0, 0], [-1, 0, 0, 0], [0, 0, r2, 0], [0, 0, 0, r2*sp.sin(th)**2]])
E = einstein(g, (l, u, th, ph))
def dust(e): return sp.simplify(on(e).subs(q, 0).doit())
want = -2*R*R.diff(l, 2)/r2      # 8 pi T_{lam lam}; positive for R''<0, no S in numerator
print("null dust: E_ll - (-2RR''/r^2) =", dust(E[0, 0]-want),
      "| others:", [dust(E[i, j]) for i, j in ((0, 1), (1, 1), (2, 2))])
print("string dust: 8piT_kn on horizon =", sp.simplify(on(E[0, 1]).subs(u, 0)),
      "| T_kk:", sp.simplify(on(E[0, 0]).subs(u, 0)), "| T_thth:", sp.simplify(on(E[2, 2])))

# 1b. The same equation S' = 1 - L R^2 - 8 pi R^2 T_kn checked on the dust FLRW side.
t = sp.symbols('t'); a, H, RR = (sp.Function(z)(t) for z in ('a', 'H', 'R'))
rho = -H.diff(t)/(4*sp.pi)
Sc = -a*RR*(H*RR+1)
lhs = sp.expand(Sc.diff(t).subs(RR.diff(t), H*RR-1).subs(a.diff(t), a*H)/a)
Lam = 3*H**2 - 8*sp.pi*rho
print("FLRW check:", sp.simplify(lhs - (1-Lam*RR**2-8*sp.pi*RR**2*rho/2)))

# 2. Critical rates as C is lowered: y0=8, y_b=2.8, H_Lambda=1.
rad = lambda y: quad(lambda z: (1+z**3)**-.5, 0, y, epsabs=1e-13)[0]/y
slope = lambda y: y*(np.sqrt(1+y**3)*rad(y)-1)
gg = lambda r: r-r**3
Jf = lambda yb: quad(lambda y: (1-3*rad(y)**2)/(y*y*np.sqrt(1+y**3)), yb, 8, epsabs=1e-13)[0]
def Fstar(A, x):
    if A <= 0: return 0.
    def end(F):
        s = solve_ivp(lambda s, Y: 4*F-s*np.sqrt(max(Y[0], 0)/(1-s)), [0, x], [0.], rtol=1e-11, atol=1e-15)
        return s.y[0, -1]-A*A
    Lb = A*A/4/x
    return brentq(end, Lb*.999, Lb*1.01+A*x+x**3+1e-9, xtol=1e-14)
RN = 3**-.5; R0, p0 = rad(8.), slope(8.)
print(f"R0={R0:.6f} R0'={p0:.6f} g(R0)={gg(R0):.6f} Nariai 2m={2*RN/3:.6f}")
for yb in (2.8, 2.791, 2.7902):
    J, p, Rb = Jf(yb), slope(yb), rad(yb); x = 1-3*Rb**2
    CN = -(2*RN/3-gg(R0))/p0
    print(f"y_b={yb}: J={J:.6f}, C giving Nariai initial mass={CN:.6f}")
    for C in (0., CN/2, CN, -.9*J, -.99*J, -J):
        Fb = (J+C)**2*3*yb**5/8
        print(f"  C={C:+.5f} C/J={C/J:+.3f} 2m(first cut)={gg(R0)-C*p0:.5f} "
              f"F*={Fstar(3**.5*(J+C)*p, x):.6f} F_b={Fb:.6f}")

    # same cap on the recorded cuts as well: early cuts cost S^2 (-R'')/(4R) = 3 S^2 y^5/8
    ys = np.linspace(yb, 8, 200); Js = np.array([J-Jf_part for Jf_part in
        [quad(lambda y: (1-3*rad(y)**2)/(y*y*np.sqrt(1+y**3)), yb, z)[0] for z in ys]])
    whole = lambda C: max(Fstar(3**.5*(J+C)*p, x), np.max(3*(C+Js)**2*ys**5/8))
    Cs = np.linspace(-J*.999, 0, 200); w = [whole(C) for C in Cs]; i = int(np.argmin(w))
    print(f"  whole-record cap: C=0 gives {w[-1]:.4f}; least over C<=0 is {w[i]:.4f} at C/J={Cs[i]/J:.3f}")

# 3. Regular-centre history reaching the record with arbitrarily small C (leading model:
#    slope c>R0' from the centre, then braked just before the first cut).
for c in (p0, 50, 500, 5000):
    print(f"  pre-record slope {c:8.3f}: C ~ g(R0)/c = {gg(R0)/c:.6f}, 2m(first cut)={gg(R0)-gg(R0)/c*p0:.6f}")
