"""Scout C, Q0367. Can proton decay modes single out one unified theory?

One agent, one method, unrefereed. Gauge-boson (dimension-six) decay only.
Formulas: coefficients c(...) from hep-ph/0403286, sec 2. Hadron matrix elements W0
from 2111.01608 (pion, kaon) and the table in 2409.08747 (eta, originally 1705.01338).
Hyper-Kamiokande efficiencies and backgrounds from 1805.04163.
Limits: Super-Kamiokande, as quoted in 2409.08747, 2409.19633, 2510.26232.

Part A: how well can a general SU(5) copy the pattern of flipped SU(5)?
Part B: with every theory as visible as today's limits allow, how well does
        Hyper-Kamiokande (1.9 Mton yr) tell the benchmarks apart?
Run: python C-proton-modes.py   (under a minute; set OMP_NUM_THREADS=1 to keep it to one core)
"""
import numpy as np
from scipy.optimize import minimize
from scipy.linalg import expm
MP, MPI, META, MK = .93827, .13498, .54786, .4976
ph = lambda m: (1 - m*m/MP**2)**2
WPI, WETA, WK0, WKs, WKd = .159, .006, .0854, .0398, .109   # mixed chirality, GeV^2
s, c = .2250, np.sqrt(1 - .2250**2)
V = np.array([[c, s, .0037], [-s, c, .041], [.0055, -.041, 1.]], complex)
u_, _, w_ = np.linalg.svd(V); V = u_ @ w_
CH = ['e pi0', 'mu pi0', 'e eta', 'mu eta', 'e K0', 'mu K0', 'nu pi+', 'nu K+']

def rates(k1, k2, V1, V2, V3, V4):
    """k1, k2 are the squared couplings over masses; returns the 8 partial widths."""
    A = V1 @ V
    cec = k1*(V1[0, 0]*V2 + np.outer((V2 @ V.conj().T)[:, 0], A[0]))      # [lepton, down]
    ce = k1*V1[0, 0]*V3.T + k2*np.outer((A @ V4.conj().T @ V3)[0], (V4 @ V.conj().T)[:, 0])
    # neutrino, in the charged-lepton basis (the sum over neutrinos doesn't care): [down, dc, l]
    cn = k1*np.einsum('a,bl->abl', A[0], V3) + k2*np.einsum('ba,l->abl', V4, (A @ V4.conj().T @ V3)[0])
    sq = lambda l, d: abs(cec[l, d])**2 + abs(ce[l, d])**2
    r = [ph(MPI)*WPI**2/2*sq(0, 0), ph(MPI)*WPI**2/2*sq(1, 0),
         ph(META)*WETA**2*sq(0, 0), ph(META)*WETA**2*sq(1, 0),
         ph(MK)*WK0**2*sq(0, 1), ph(MK)*WK0**2*sq(1, 1),
         ph(MPI)*WPI**2*(abs(cn[0, 0])**2).sum(),
         ph(MK)*(abs(WKs*cn[0, 1] + WKd*cn[1, 0])**2).sum()]
    return np.array(r)

I = np.eye(3, dtype=complex)
def U(p):
    a = np.zeros((3, 3), complex); a[0, 1], a[0, 2], a[1, 2] = p[0]+1j*p[1], p[2]+1j*p[3], p[4]+1j*p[5]
    return expm(a - a.conj().T + 1j*np.diag([p[6], p[7], p[8]]))
def flipped(row):
    r = np.array(row, complex); r /= np.linalg.norm(r)          # row = charged-lepton mix, (U_l) first column
    M = np.linalg.qr(np.column_stack([r, I[:, 0], I[:, 1]]))[0]; M[:, 0] = r
    return rates(0, 1, I, I, V.conj().T @ M.T, I)
B = {'SU(5) minimal': rates(1, 0, I, I, I, I),
     'SO(10) equal masses': rates(1, 1, I, I, I, I),
     'flipped, normal order': flipped([.825, .26, np.sqrt(1-.825**2-.26**2)]),   # 2003.03285 eqs for U_l
     'flipped, inverted order': flipped([.149, .75, np.sqrt(1-.149**2-.75**2)])}
# purely chiral instanton pattern (2612.19036): eta/pi0 = 0.51; K0 mu from their 0.21 coefficient; nu pi+ = 2 by isospin
p0 = ph(MPI)*.107**2
B['instanton (chiral)'] = np.array([p0, .0, .51*p0, 0, 0, .21**2*ph(MK)*.043**2, 2*p0, 0])
print('Rates relative to e pi0 + mu pi0'); print(' '*24 + ''.join(f'{x:>9}' for x in CH))
for n, r in B.items(): print(f'{n:24}' + ''.join(f'{x:9.4f}' for x in r/(r[0]+r[1])))

# ---- Part A -------------------------------------------------------------
print('\nA. General SU(5) (free mixings) copying flipped SU(5): worst fractional miss')
rng = np.random.default_rng(1)
def f(p, t, idx):
    r = rates(np.exp(p[27]), 0, U(p[:9]), U(p[9:18]), U(p[18:27]), I)
    return ((np.sqrt(r[idx]) - np.sqrt(t[idx]))**2).sum()/t[idx].sum()
for n in ['flipped, normal order', 'flipped, inverted order']:
    t = B[n]/B[n][6]
    for lab, idx in [('six charged-lepton modes and nu pi+', [0, 1, 2, 3, 4, 5, 6]), ('all, including nu K+', list(range(8)))]:
        best = min((minimize(f, np.r_[rng.normal(size=27), 0], args=(t, idx), method='BFGS', options={'maxiter': 400}) for _ in range(6)), key=lambda z: z.fun)
        p = best.x; r = rates(np.exp(p[27]), 0, U(p[:9]), U(p[9:18]), U(p[18:27]), I)
        print(f' {n:24}{lab:38} {max(abs(r[i]-t[i])/t[idx].max() for i in idx):.4f}  nu K+/nu pi+ = {r[7]/r[6]:.3f} (flipped: 0)')

# ---- Part B -------------------------------------------------------------
NP = 3.343e32*1900                                              # protons times years in 1.9 Mton yr
lim = np.array([2.4e34, 1.6e34, 1.4e34, 7.3e33, 1.0e33, 3.6e33, 3.5e32, 7e33])      # e K0 is a rough value and never binds
eff = np.array([.381, .37, .29, .26, .10, .17, 0, .235])        # eta: 2409.19633 table; mu K0: 2208.13188; mu pi0, e K0 are guesses
bkg = np.array([1.3, 1.3, 2.1, 4.7, 20., 29., 0, 3.0])          # events in 1.9 Mton yr at Super-K or Hyper-K rates
sig_nupi = 1/(3.5e32*np.sqrt(1.9/.484))/1.64                    # rate error for nu pi+, scaled from SK
theta = {'eta': .5, 'K': .15}                                    # fractional nuisance on the rates
def chi2(true, alt, scale=1.0):
    """median log-likelihood ratio, alternative scaled freely, matrix-element errors profiled"""
    mu = lambda r, a, b: r*NP*eff*np.array([1, 1, a, a, b, b, 0, b]) + bkg
    n = mu(true*scale, 1, 1)
    def g(q):
        a, b = np.exp(q[1]), np.exp(q[2]); m = mu(alt*np.exp(q[0]), a, b)
        ok = eff > 0
        m, k = m[ok], n[ok]; x = 2*(m - k + k*np.log(k/m)).sum()
        return x + ((true[6]*scale - alt[6]*np.exp(q[0]))/sig_nupi)**2 + (q[1]/theta['eta'])**2 + (q[2]/theta['K'])**2
    return min(minimize(g, [z, 0, 0], method='Nelder-Mead', options={'maxiter': 2000}).fun for z in (-3, -1, 0, 1, 3))
def top(r):                                                     # largest rate today's limits allow
    return r/max(r*lim)
print('\nB. Expected signal events in 1.9 Mton yr, each theory at the largest rate limits allow')
print(' '*24 + ''.join(f'{x:>9}' for x in CH))
for n, r in B.items(): print(f'{n:24}' + ''.join(f'{x:9.1f}' for x in top(r)*NP*eff))
for sc in (1, .5):
    print(f'\n   sqrt(-2 ln L ratio), true theory (row) against wrong one (column), rate = {sc} x largest allowed')
    print(' '*24 + ''.join(f'{x[:13]:>15}' for x in B))
    for n in B: print(f'{n:24}' + ''.join(f'{np.sqrt(max(0, chi2(top(B[n]), top(B[m]), sc))):15.1f}' for m in B))
