"""D263 route C. Three sources, one modular energy, one ball. Free scalar chain, vacuum reduced to n sites.
Checks: Delta S and S_rel split <K> differently for coherent, squeezed and noisy sources with equal <K>.
Second part: exact ratio Delta S/<K> for heat in a 1+1 CFT interval (Calabrese-Cardy entropy).
Run: OMP_NUM_THREADS=1 python c_sources.py   (about 20 s)"""
import mpmath as mp
mp.mp.dps = 70
n, N, m = 10, 200, mp.mpf('0.02')

def correlators():
    w = [mp.sqrt(m**2 + 4*mp.sin(mp.pi*k/N)**2) for k in range(N)]
    c = [[mp.cos(2*mp.pi*((k*r) % N)/N) for k in range(N)] for r in range(n)]
    x = [mp.fsum(c[r][k]/w[k] for k in range(N))/(2*N) for r in range(n)]
    p = [mp.fsum(c[r][k]*w[k] for k in range(N))/(2*N) for r in range(n)]
    return (mp.matrix(n, n, ), mp.matrix(n, n), x, p)

_, _, x, p = correlators()
X = mp.matrix(n, n); P = mp.matrix(n, n)
for i in range(n):
    for j in range(n):
        X[i, j], P[i, j] = x[abs(i-j)], p[abs(i-j)]

def fsym(A, f):                      # function of a symmetric matrix
    e, V = mp.eigsy(A)
    return V*mp.diag([f(v) for v in e])*V.T

def entropy(X, P):
    r = fsym(X, mp.sqrt)
    e, _ = mp.eigsy(r*P*r)
    s = mp.mpf(0)
    for v in e:
        v = mp.sqrt(v)
        s += (v+.5)*mp.log(v+.5) - (v-.5)*mp.log(v-.5)
    return s

# K = pi.Npi.pi/2 + phi.Mphi.phi/2, from  C = sqrt(X^1/2 P X^1/2)
r, ri = fsym(X, mp.sqrt), fsym(X, lambda v: 1/mp.sqrt(v))
G = r*P*r
g = lambda v: mp.log((mp.sqrt(v)+.5)/(mp.sqrt(v)-.5))/mp.sqrt(v)
Npi = r*fsym(G, g)*r                 # couples pi pi
Mphi = ri*fsym(G, lambda v: v*g(v))*ri   # couples phi phi
S0 = entropy(X, P)
K0 = (tr := lambda A: mp.fsum(A[i, i] for i in range(n)))(Npi*P + Mphi*X)/2
# check: S0 = <K> + log Z
e, _ = mp.eigsy(G)
logZ = -mp.fsum(mp.log(2*mp.sinh(mp.log((mp.sqrt(v)+.5)/(mp.sqrt(v)-.5))/2)) for v in e)
print('vacuum: S0 =', mp.nstr(S0, 8), ' S0 - K0 - logZ =', mp.nstr(S0-K0-logZ, 3))

v = mp.matrix([mp.exp(-(mp.mpf(i)-mp.mpf(n-1)/2)**2/4) for i in range(n)])   # bump in the middle
quad = (v.T*Mphi*v)[0]/2

def squeeze(s):                      # local symplectic map on the two middle sites
    D = mp.eye(n); Di = mp.eye(n)
    for i in (n//2-1, n//2): D[i, i], Di[i, i] = mp.exp(s), mp.exp(-s)
    return D*X*D, Di*P*Di
dK = lambda A, B: tr(Npi*(B-P) + Mphi*(A-X))/2

print('\n  <K>      source     Delta S      S_rel     Delta S/<K>')
for kap in ['0.001', '0.1', '1', '10', '1000']:
    kap = mp.mpf(kap)
    print('%8s  %-9s %11s %11s %9s' % (mp.nstr(kap, 4), 'coherent', '0', mp.nstr(kap, 5), '0'))
    s = mp.findroot(lambda s: dK(*squeeze(s))-kap, (mp.mpf('.001'), mp.mpf(3)), solver='anderson', tol=1e-25)
    d = entropy(*squeeze(s))-S0
    print('%8s  %-9s %11s %11s %9s' % ('', 'squeezed', mp.nstr(mp.chop(d, 1e-20), 5), mp.nstr(kap-d, 5), mp.nstr(mp.chop(d/kap, 1e-15), 4)))
    d = entropy(X + (kap/quad)*v*v.T, P)-S0       # random kicks: a mixture of coherent states
    print('%8s  %-9s %11s %11s %9s' % ('', 'random', mp.nstr(d, 5), mp.nstr(kap-d, 5), mp.nstr(d/kap, 4)))

print('\nHeat in a 1+1 CFT interval of half-width R. y = 2 pi R kT/(hbar c)')
print('   y     Delta S/<K> = 6 ln(sinh y / y)/y^2')
for y in ['0.1', '1', '3', '10', '100', '1000']:
    y = mp.mpf(y)
    print('%6s   %s' % (mp.nstr(y, 4), mp.nstr(6*mp.log(mp.sinh(y)/y)/y**2, 5)))
