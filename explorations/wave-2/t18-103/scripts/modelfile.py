"""arXiv:1401.3345v2 (Comput. Phys. Commun. 203 (2016) 18), last appendix: the parameter settings used to compare its left-right
FeynRules model file between programs. Same signs and names as our potential. Checks the reading of the couplings against the
masses the paper prints, then finds how far out the potential drops below the paper's own vacuum. Tree level, floats."""
from fractions import Fraction as F
import numpy as np
from scipy.optimize import brentq
import sympy as sp
C = dict(l1='0.118', l2='0.2', l3='-0.234', l4=0, r1='0.003', r2='0.001', r3='1.25', r4='0.125', a1='0.5', a2='0.5', a3='0.5')
def value():
    """Exact quartic at P = diag(1, i) with no triplet, from the traces in the paper's potential."""
    P = sp.diag(1, sp.I); s2 = sp.Matrix([[0, -sp.I], [sp.I, 0]]); Pt = s2*P.conjugate()*s2; l = {k: sp.Rational(str(v)) for k, v in C.items()}
    x, z, zc = (P*P.H).trace(), (Pt*P.H).trace(), (Pt.H*P).trace()
    return sp.nsimplify(sp.expand(l['l1']*x**2 + l['l2']*(z**2 + zc**2) + l['l3']*z*zc + l['l4']*x*(z + zc)))
if __name__ == '__main__':
    c = {k: float(F(str(v))) for k, v in C.items()}
    k1, kp, vR = .22791, .246, 2.5432          # TeV; k1 and vR are printed, k+ = 246 GeV is our reading
    k2 = np.sqrt(kp**2 - k1**2); km2 = k1**2 - k2**2
    print(f'k2 = {1000*k2:.1f} GeV, k+ = {1000*kp:.1f} GeV')
    print(f"M_A1 = {1000*np.sqrt(c['a3']*vR**2/2*kp**2/km2 - 2*kp**2*(2*c['l2'] - c['l3'])):.1f} GeV (paper 1476.3), M_A2 = {1000*np.sqrt(.5*vR**2*(c['r3'] - 2*c['r1'])):.1f} (paper 2005.7)")
    # neutral real fields k1, k2, vR: V = -m1 x - 2 m2 z - m3 B + V4, x = (k1^2+k2^2)/2, z = k1 k2, B = vR^2/2
    q = lambda a, b, r: (lambda x, z, B: c['l1']*x*x + (2*c['l2'] + c['l3'])*z*z + 2*c['l4']*x*z + c['r1']*B*B + c['a1']*x*B + 2*c['a2']*z*B + c['a3']*B*b*b/2)((a*a + b*b)/2, a*b, r*r/2)
    h = 1e-5; p = np.array([k1, k2, vR]); g = [(q(*(p + h*e)) - q(*(p - h*e)))/(2*h) for e in np.eye(3)]
    m1, m2, m3 = np.linalg.solve(np.array([[k1, 2*k2, 0], [k2, 2*k1, 0], [0, 0, vR]]), g)
    vac = q(*p) - m1*(k1**2 + k2**2)/2 - 2*m2*k1*k2 - m3*vR**2/2
    U = lambda v: q(*v) - m1*(v[0]**2 + v[1]**2)/2 - 2*m2*v[0]*v[1] - m3*v[2]**2/2; h = 1e-3; e = np.eye(3)*h
    H = np.array([[(U(p + e[i] + e[j]) - U(p + e[i] - e[j]) - U(p - e[i] + e[j]) + U(p - e[i] - e[j]))/(4*h*h) for i in range(3)] for j in range(3)])
    ev = np.linalg.eigvalsh(H); print('CP-even squared masses', np.round(ev, 4), 'TeV^2, so', 'the assumed vacuum is a saddle' if ev[0] < 0 else 'a minimum', '(paper prints 120.0, 197.0, 1502.1 GeV, which leave out alpha1, alpha2 mixing: 2 rho1 vR^2 alone gives', f"{1000*np.sqrt(2*c['r1'])*vR:.1f})")
    # along the bidoublet s diag(1, i)/sqrt(2) with no triplet: x = s^2, Re z = 0
    f = lambda s: -m1*s*s + (c['l1'] - 2*c['l2'] + c['l3'])*s**4 - vac
    print(f'm1 = {m1:.4f}, m2 = {m2:.4f}, m3 = {m3:.4f} TeV^2; vacuum depth {vac:.4f} TeV^4; the potential drops below it once Tr P^t P > ({brentq(f, 1e-3, 100):.3f} TeV)^2')
    print(f'lowest quartic along the bidoublet: {value()} at diag(1, i), or {value()/4} per (Tr P^t P)^2; size of the bounce action about {8*np.pi**2/3/.516:.0f}')
