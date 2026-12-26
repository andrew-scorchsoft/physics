"""arXiv:2501.14669v2, Appendix D. Runs the printed one-loop equations for the two light doublets from m_H = 1e10 GeV
up to v_R = 1e18 GeV, starting from the printed couplings, and compares two tests of stability:
  the paper's    l1 + 2 l2 + l3 > 0
  the exact one  l3 > -2 sqrt(l1 l2)   (l4 to l7 are printed as 0 or about 1e-6, and stay there)
One loop only; the paper uses two. Top Yukawa at the top mass is not printed there, so we try a range."""
import numpy as np
from scipy.integrate import solve_ivp
def beta(t, y, H):
    g1, g2, g3, yt, l1, l2, l3, l7 = y; k = 1/(16*np.pi**2)
    b1, b2 = (4.2, -3.0) if H else (4.1, -19/6)
    G = 9/5*g1**2 + 9*g2**2
    d = [b1*g1**3, b2*g2**3, -7*g3**3, yt*(4.5*yt**2 - 17/20*g1**2 - 9/4*g2**2 - 8*g3**2)]
    top = 12*l1*yt**2 - 6*yt**4; ga = 27/200*g1**4 + 9/20*g1**2*g2**2 + 9/8*g2**4
    if not H: return k*np.array(d + [24*l1**2 - G*l1 + ga + top, 0, 0, 0])
    d += [24*l1**2 + 2*l3**2 + 2*l3*l7 + l7**2 - G*l1 + ga + top,
          24*l2**2 + 2*l3**2 + 2*l3*l7 + l7**2 - G*l2 + ga,
          12*l1*l3 + 4*l1*l7 + 12*l2*l3 + 4*l2*l7 + 4*l3**2 + 2*l7**2 - G*l3 + 27/100*g1**4 - 9/10*g1**2*g2**2 + 9/4*g2**4 + 6*l3*yt**2,
          4*l1*l7 + 4*l2*l7 + 8*l3*l7 + 4*l7**2 - G*l7 + 9/5*g1**2*g2**2 + 6*l7*yt**2]
    return k*np.array(d)
def run(yt0, l=(7.8e-3, .3, -.3, 0.), mH=1e10):
    g = [np.sqrt(4*np.pi*a) for a in (0.01024, 0.0340, 0.1094)]; mt = 162.8
    a = solve_ivp(beta, [np.log(mt), np.log(mH)], g + [yt0, .13, 0, 0, 0], args=(False,), rtol=1e-8).y[:, -1]
    s = solve_ivp(beta, [np.log(mH), np.log(1e18)], list(a[:4]) + list(l), args=(True,), rtol=1e-8, dense_output=True)
    return a, s
if __name__ == '__main__':
    for yt0 in (.92, .935, .95):
        a, s = run(yt0); print(f'\ntop Yukawa {yt0} at 162.8 GeV; one-loop SM Higgs coupling at 1e10 GeV = {a[4]:.4f} (printed start: 0.0078)')
        print('  log10(mu)   l1      l2      l3      paper test   exact margin l3+min(l7,0)+2sqrt(l1 l2)   lowest V4/|field|^4')
        for L in (10, 10.5, 11, 12, 13, 14, 15, 16, 17, 18):
            l1, l2, l3, l7 = s.sol(L*np.log(10))[4:]; c = l3 + min(l7, 0); x = np.linspace(0, 1, 100001)
            low = (l1*x**2 + l2*(1-x)**2 + c*x*(1-x)).min()
            print(f'  {L:5}    {l1:.4f}  {l2:.4f}  {l3:.4f}   {l1+2*l2+l3:+.4f}      {c+2*np.sqrt(max(l1,0)*l2):+.4f}   {low:+.5f}')
