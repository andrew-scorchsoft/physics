"""D29, second methods.  Shares no integral with j_jitter.py.
A. Position space, imaginary time: the correlated part for small jitter is
   X_corr = <v^2> int d^3r c(r) w(r), with w(r) built from one-dimensional Bessel integrals.
B. A mass as regulator and plain finite differences in (p0,p): a uniform frame tilted by v,
   and the fermion's shift in a uniform frame.
C. Energy put into empty space if the frames also change at random in time (Monte Carlo).
D. A cutoff that isn't monotone: what tuning looks like."""
import numpy as np
from scipy.special import spherical_jn as j
from numpy.polynomial.legendre import leggauss
def logs(a, b, n, m=12):
    x, w = leggauss(m); e = np.linspace(np.log(a), np.log(b), n+1)
    t = np.concatenate([(q-p)/2*x+(p+q)/2 for p, q in zip(e[:-1], e[1:])])
    return np.exp(t), np.concatenate([(q-p)/2*w for p, q in zip(e[:-1], e[1:])])*np.exp(t)
# A
x, wx = leggauss(160); q, wq = 3.6*(x+1), 3.6*wx; f = np.exp(-q*q); me = wq*q*q/(2*np.pi**2)
tau, wt = logs(1e-3, 60., 9); r, wr = logs(2e-2, 40., 12)
E = np.exp(-np.outer(q, tau)); jr = [j(n, np.outer(r, q)) for n in (0, 1, 2)]; jx = jr[1]/np.outer(r, q)
J = lambda ker, w: (ker*(me*w))@E
A, B = J(jx, q*q*f), J(jr[2], q*q*f)
K = 2*(J(jr[0], q**4*f)*J(jr[0], f)+J(jr[1], q**4*f)*J(jr[1], f)-J(jr[1], q*q*f)**2-(3*A*A-2*A*B+B*B))/3
w = -6*np.pi**2*2*(K*(tau**2-r[:, None]**2/3))@wt      # 2: both signs of tau
print('A. scalar, small jitter: X = 2 + <v^2> (-1 + corr)')
for l in (.3, 1, 2, 5):
    print(f'   l={l:4}: Gauss c {-1+(4*np.pi*r*r*wr*w*np.exp(-r*r/2/l/l)).sum():9.5f}   exp c {-1+(4*np.pi*r*r*wr*w*np.exp(-r/l)).sum():9.5f}')
print(f'   c=1: {-1+(4*np.pi*r*r*wr*w).sum():.4f} (exact -2).  share of the integral where w > 0: {(4*np.pi*r*r*wr*np.maximum(w, 0)).sum():.4f}, where w < 0: {(4*np.pi*r*r*wr*np.minimum(w, 0)).sum():.4f}')
# B
def Pi(p0, p, v, M):               # p along x or z, frame along z
    z, wz = leggauss(28); n = 16; ph = 2*np.pi*(np.arange(n)+.5)/n; k, wk = logs(M*1e-3, 14., 14)
    k, z, ph = k[:, None, None], z[None, :, None], ph[None, None]; s = np.sqrt(1-z*z)
    kv = k*np.stack(np.broadcast_arrays(s*np.cos(ph), s*np.sin(ph), z+0*ph)); pv = np.array(p)[:, None, None, None]
    a, b = kv+pv/2, -kv+pv/2; Ea, Eb = np.sqrt((a*a).sum(0)+M*M), np.sqrt((b*b).sum(0)+M*M); S = Ea+Eb; g = 1/np.sqrt(1-v*v)
    F = lambda e, c: np.exp(-(g*(e-v*c[2]))**2+M*M)
    val = F(Ea, a)*F(Eb, b)*S/(S*S-p0*p0)*(1-((a*b).sum(0)+M*M)/(Ea*Eb))
    return -2/(2*np.pi)**3*2*np.pi/n*np.einsum('i,j,ijk->', wk*k[:, 0, 0]**3/k[:, 0, 0], wz, val)
def d2(F, h): return (16*(F(h)+F(-h))-F(2*h)-F(-2*h)-30*F(0))/(12*h*h)   # +-p: a tilted frame has a term odd in p
print('B. uniform frame moving at v, one lab clock: X by finite differences, against 2/(1+v^2)')
for v in (0, .3, .6, .8):
    o = []
    for M in (.02, .01):
        h = M/10; t = d2(lambda e: Pi(e, (0, 0, 0), v, M), h); xx = d2(lambda e: Pi(0, (e, 0, 0), v, M), h); zz = d2(lambda e: Pi(0, (0, 0, e), v, M), h)
        o.append(6*np.pi**2*(t+(2*xx+zz)/3))
    print(f'   v={v}: M=0.02 {o[0]:.4f}, M=0.01 {o[1]:.4f}, formula {2/(1+v*v):.4f}')
def Sig(p0, p, m):                 # coefficients of gamma^0 and gamma^z in Sigma/g^2
    z, wz = leggauss(32); k, wk = logs(m*1e-4, 8., 16); k, z = k[:, None], z[None]
    o = np.sqrt(k*k+p*p-2*k*p*z+m*m); S = k+o; f = np.exp(-k*k)/(2*o)/2*k*k/(4*np.pi**2)
    I = lambda y: np.einsum('i,j,ij->', wk, wz, y)
    return I(f*(1/(p0-S)+1/(p0+S))), I(f*z*(-1/(p0-S)+1/(p0+S)))
for m in (.02, .005):
    h = m/10; a = (8*Sig(h, 0, m)[0]-Sig(2*h, 0, m)[0])/(6*h); b = (8*Sig(0, h, m)[1]-Sig(0, 2*h, m)[1])/(6*h)
    print(f'   fermion Z, scalar mass {m}: {24*np.pi**2*(a+b):.4f} (j_jitter: -0.5)')
# C
rng = np.random.default_rng(1); N = 4_000_000
def heat(l):
    s = .8/max(1, l/2); Q = [rng.gamma(4., s/2, N), rng.gamma(4., s/2, N), rng.gamma(2., s/2, N)]
    pdf = 1.
    for y, n in zip(Q, (4, 4, 2)): pdf = pdf*y**(n-1)*np.exp(-2*y/s)/((s/2)**n*{4: 6, 2: 1}[n])/(4*np.pi*y*y)
    d = []
    for i in range(3):
        u = rng.normal(size=(3, N)); d.append(u/np.sqrt((u*u).sum(0)))
    a, b, c = Q; mu = (d[0]*d[1]).sum(0); K2 = ((a*d[0]+b*d[1]+c*d[2])**2).sum(0); W = a+b+c
    y = np.exp(-a*a-b*b)*(a**4+b**4+2*mu*a*a*b*b)/3*(1-mu)*W/(2*c)*(2*np.pi)**2*l**4*np.exp(-l*l*(W*W+K2)/2)/(2*np.pi)**9/pdf
    return y.mean(), y.std()/np.sqrt(N)
print('C. heating: energy density per unit time = kappa g^2 <v^2> Lambda^5')
for l in (.1, .3, 1, 3):
    k, e = heat(l); L = (3.7e-11/6.6e32/(4*np.pi/137*.1*k))**.2
    print(f'   l={l}: kappa = {k:.3e} +- {e:.0e};  below critical density for 13.8 Gyr needs Lambda < {L:.1e} eV (g^2/4pi=1/137, <v^2>=0.1)')
# D
k, wk = logs(1e-4, 40., 20); z, wz = leggauss(200); print('D. f = (1 + a k^2) exp(-k^2), uniform frame at v, one lab clock: X')
for a in (0, 1, 3, 6, 12):
    fp = lambda D: (2*a*D-2*D*(1+a*D*D))*np.exp(-D*D); o = []
    for v in (0, .3, .5, .7, .9, .97):
        g = 1/np.sqrt(1-v*v); o.append(1+2*np.einsum('i,j,ij->', wk*k, wz/2, fp(g*np.outer(k, 1-v*z))*fp(g*np.outer(k, 1+v*z))))
    print(f'   a={a}: '+', '.join(f'{y:7.3f}' for y in o)+'   (v = 0, .3, .5, .7, .9, .97)')
