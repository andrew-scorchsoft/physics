"""Every printed set of quartic couplings we found for a left-right model with a bidoublet and triplets.
Each is tested by a direct search over all 20 real field components (method 1) and, when alpha2 = beta = 0,
by the reduced scan (method 2). 'proof' says whether a short argument settles it. Usage: python benchmarks.py"""
import numpy as np
from lrmodel import lowest, reduced, published_list, PLANTED
def low_scalar(MH3, MHpp, MH2, MH1, vR=10e3):          # 2012.13686 Table 2 (masses in GeV), relations from its Table 5, turned into couplings.
    # The paper never prints rho4. It is left at 0 here. Its Appendix B asks for |rho4| < rho2 + (rho3 - 2 rho1)/2, and the floor holds for any such value
    r1 = MH3**2/(2*vR**2); return dict(l1=.13, r1=r1, r2=MHpp**2/(2*vR**2), r3=2*r1 + 2*MH2**2/vR**2, a3=2*MH1**2/vR**2)
B = {
 '1907.07153 sec. 6 benchmark':  dict(l1=1, l2=.5, l3=3, l4=-.5, r1=1, r2=.5, r3=3, r4=-.5, a1=.5, a3=.5),
 '1907.07153 eq. (7.1), start of running': dict(l1=.0625, r1=.01, r2=.0005, r3=.0226, a1=.01, a3=.64),
 '2012.13686 Table 2 BP1': low_scalar(40, 8e3, 8e3, 1e4), '2012.13686 Table 2 BP2': low_scalar(500, 8e3, 8e3, 1e4),
 '2012.13686 Table 2 BP3': low_scalar(1e3, 8e3, 8e3, 1e4), '2012.13686 Table 2 BP4': low_scalar(2e3, 8e3, 8e3, 1e4),
 '2012.13686 Table 2 BP5': low_scalar(2e3, 1e4, 1e4, 1e4),
 '1909.02018 BP1': dict(l1=.13, l3=1.2040, r1=.13414, r2=1.2613, r3=1.5140, a2=.30246, a3=.10765),
 '1909.02018 BP2': dict(l1=.13, l3=.88814, r1=.11146, r2=1.4109, r3=1.5489, a2=.15557, a3=.11185),
 '1909.02018 BP3': dict(l1=.13, l3=.6, r1=.001, r2=.900218, r3=.900215, a3=1.14815),
 '1909.02018 BP4': dict(l1=.13, l3=.6, r1=.002, r2=.401126, r3=.401126, r4=.040113, a3=.378138),
 '2212.05829 BP1': dict(l1=.13, l3=1.95024, r1=.40055, r2=.88258, r3=1.35815, a2=.27152, a3=.82883),
 '2212.05829 BP2': dict(l1=.13, l3=.66708, r1=.411194, r2=.63584, r3=1.711196, a2=.340437, a3=.603991),
 '2212.05829 BP3': dict(l1=.13, l3=1.548816, r1=.350746, r2=.847746, r3=1.14436, a2=.2123735, a3=.09274),
 '2212.05829 BPF1': dict(l1=.13, l3=3.452, r1=.0264, r2=1.0542, r3=2.6854, a3=.5796),
 '2212.05829 BPF2': dict(l1=.13, l3=1.3374, r1=.0386, r2=.5973, r3=2.0801, a3=.4494),
 '2212.05829 BPF3': dict(l1=.13, l3=2.284, r1=.0787, r2=.2495, r3=3.3698, a3=.3537),
 '2202.11638 BP1': dict(l1=.129, l3=.1, r1=.04, r2=.0002, r3=.08357, a3=3.4),
 '1604.06987 example': dict(l1=.13, r1=1, r2=7.5e-4, r3=2.003, a3=1.39),
 '1712.05351 best point': dict(l1=.13, r1=.014, r2=.011, r3=.073, a3=2),
}
def region(c):
    g = lambda k: c.get(k, 0)
    return g('r1') > 0 and g('r2') >= 0 and g('r3') >= 2*g('r1') and abs(g('r4')) <= g('r2') + (g('r3') - 2*g('r1'))/2
def proof(c):
    """True when stability follows from Theorem A by hand. Case 0: alpha2 = 0, alpha1 and alpha1 + alpha3 >= 0, and
    l4^2 < l1 (l3 - 2|l2|), so the bidoublet part is positive. Case i: alpha2 = l4 = 0, with l3 >= 2|l2|, where the ends are enough.
    Case ii: l2 = l4 = alpha1 = 0 and alpha3 >= 0, l3 >= 0, where r1(l1+l3) > alpha2^2 is enough."""
    g = lambda k: c.get(k, 0)
    if not region(c) or any(g(k) for k in ('b1', 'b2', 'b3')): return False
    k = g('l3') - 2*abs(g('l2'))
    if not g('a2') and g('l4')**2 < g('l1')*k and min(g('a1'), g('a1') + g('a3')) >= 0: return True
    if not g('a2') and not g('l4') and g('l3') >= 2*abs(g('l2')) and g('l1') > 0:
        return min(g('a1'), g('a1') + g('a3')) + 2*np.sqrt(g('l1')*g('r1')) > 0
    return not (g('l2') or g('l4') or g('a1')) and min(g('a3'), g('l3')) >= 0 and g('r1')*(g('l1') + g('l3')) > g('a2')**2
if __name__ == '__main__':
    print('Planted failures first:')
    for n, c in PLANTED.items(): print(f'  {n}: list accepts {published_list(c)}, direct search {lowest(c)[0]:+.5f}, reduced {reduced(c, 61):+.5f}')
    bad = 0
    for n, c in B.items():
        v = lowest(c, 40)[0]; r = None if c.get('a2') else reduced(c, 61); bad += v < 0
        lst = 'n/a (alpha2 is not 0)' if c.get('a2') else published_list(c)
        print(f'{n:40s} lowest V4/|field|^4 = {v:.2e}  reduced {"n/a" if r is None else f"{r:+.4f}"}  list {lst}  good-vacuum region {region(c)}  proof {proof(c)}')
    print('unstable:', bad, 'of', len(B))
