#!/usr/bin/env python3
"""Independent arithmetic controls for the neutral threshold audit.

Exact SymPy. No import from D431. Tests tensor and logarithmic normalizations,
not completeness of the full string annulus or charged analyticity.
"""
import sympy as S
from itertools import permutations

pi = S.pi
h = S.Rational(1, 2)
T = 1/(2*pi)**3
k2 = (2*pi)**7/2
L4 = 4*pi
I4 = 1/(16*pi**2)
I6 = pi**3/(2*pi)**6/2
assert I6 == 1/(128*pi**3)
assert k2*T == 2*pi**3*L4

# Independent exact arbitrary-angle four-photon fields, all momenta incoming.
r = S.symbols('r', real=True)
c, sn = (1-r*r)/(1+r*r), 2*r/(1+r*r)
eta = S.diag(-1, 1, 1, 1)
def leg(cos, sin, energy, helicity):
    p = energy*S.Matrix([-1, sin, 0, cos])
    e = S.Matrix([0, cos, S.I*helicity, -sin])/S.sqrt(2)
    return p, p*e.T-e*p.T

P, F = zip(leg(1, 0, 1, 1), leg(-1, 0, 1, 1),
           leg(c, sn, -1, -1), leg(-c, -sn, -1, -1))
def dot(f, g):
    return S.simplify(S.trace(f.T*eta*g*eta))
def stress(f, g):
    return (f*eta*g.T+g*eta*f.T-eta*dot(f,g)/2).applyfunc(S.simplify)
def tr(*fs):
    m = S.eye(4)
    for f in fs:
        m = m*eta*f
    return S.trace(m)
X = S.simplify(dot(F[0], F[1])*dot(F[2], F[3]))
assert X == 16
Q = S.simplify(sum(tr(*(F[i] for i in p))
                   -tr(F[p[0]], F[p[1]])*tr(F[p[2]], F[p[3]])/4
                   for p in permutations(range(4))))
assert Q == 4*X                 # quartic DBI coefficient Q/(8T) = X/(2T)
assert stress(F[0], F[1]) == S.zeros(4)
for a,b,i,j in ((0,2,1,3),(0,3,1,2)):
    A, B = stress(F[a], F[b]), stress(F[i], F[j])
    assert S.simplify(S.trace(eta*A)) == 0
    assert dot(A,B) == X       # crossed graviton equals same-helicity scalar pair
for p,f in zip(P,F):
    assert S.simplify((p.T*eta*p)[0]) == 0
    assert (f*eta*p).applyfunc(S.simplify) == S.zeros(4,1)

# Check H1:H2=-3 q1.q2 F1:F2 for on-shell tangent photon mixing.
# Use exact Euclidean normal q, Lorentzian tangent metric and Fourier derivatives i.
G = [-1]+[1]*9
q1 = [1,-2,3,0,2,-1]
q2 = [-2,1,0,4,-1,3]
def H(p, f, q):
    K = list(p)+q
    def b(i,j): return f[i,j] if i<4 and j<4 else 0
    return {(i,j,k): S.I*(K[i]*b(j,k)+K[j]*b(k,i)+K[k]*b(i,j))
            for i,j,k in permutations(range(10),3)}
A,B = H(P[0],F[0],q1), H(P[1],F[1],q2)
HH = S.simplify(sum(G[i]*G[j]*G[k]*v*B[i,j,k] for (i,j,k),v in A.items()))
assert HH == -3*sum(a*b for a,b in zip(q1,q2))*dot(F[0],F[1])

# Feynman-parameter calculation of the six-normal logarithms.
s, ksq, x, y, z = S.symbols('s ksq x y z', positive=True)
bubble0 = S.integrate(-2*x*(1-x)*ksq, (x,0,1))
bubbleA = S.integrate(-2*(-x*s+x*(1-x)*ksq), (x,0,1))
assert bubble0 == -ksq/3
assert bubbleA == s-ksq/3
# q1.q2=(ksq-q1²-q2²)/2; translation-invariant tadpoles have no log.
B_ratio = S.simplify(-4*k2*T*ksq*bubble0*I6/2)
assert S.simplify(B_ratio/ksq**2*4) == pi/6

# Three disk normalizations, with M²=1 and log coefficient positive in log Λ²/(-s).
F_D, f_D, R_D = 32*pi*pi**4*y/48, S.zeta(2)*y, pi*y/6
K_over_X = S.Rational(1,4)
assert S.simplify(32*pi*pi**2/2*K_over_X - 1/(2*T)) == 0
# BBG (2.14) curvature coefficient = T * π² α'² /48, α'²=y.
assert S.simplify(T*pi**2*y/48 - R_D/(64*pi**2)) == 0
c_anom = 6*S.Rational(1,120)+4*S.Rational(1,40)+S.Rational(1,10)
assert c_anom == S.Rational(1,4)
F_open = S.simplify(h*I4/(2*T)**2/K_over_X)
f_open = S.simplify(h*I4/(2*T)*4)
R_open = S.simplify(c_anom/(32*pi**2)*64*pi**2)
F_bulk = S.simplify(k2*I6/K_over_X)
f_A = S.simplify(4*pi**3*L4*s*bubbleA.subs(ksq,s)*I6 / (s*s/4))
f_B = S.simplify(B_ratio/(ksq**2/4))
R_bulk = S.simplify((4*pi**3*L4)**2*I6/(k2/(16*pi**2)))
assert (F_open,f_open,R_open)==(2*pi**4,pi/2,h)
assert (F_bulk,f_A,f_B,R_bulk)==(2*pi**4,pi/3,pi/6,h)
for D,O,C in zip((F_D,f_D,R_D),(F_open,f_open,R_open),(F_bulk,f_A+f_B,R_bulk)):
    assert S.simplify(O/D)==3/(pi*y)
    assert S.simplify(C/D)==3/(pi*y)

# The protected Fourier-series normalizations already imply the TOTAL ratio;
# the check above is about the split in the specified low-energy EFT prescription.
assert S.simplify((1/(128*pi**2))/(S.zeta(2)*y/(64*pi**3))) == 3/(pi*y)
print('Independent DBI, crossed stress and two-form tensor checks passed.')
print('Open:', F_open, f_open, R_open)
print('Bulk:', F_bulk, f_A+f_B, R_bulk, '(mixed split', f_A, '+', f_B, ')')
print('All exact arithmetic controls passed; no charged/string conclusion.')

