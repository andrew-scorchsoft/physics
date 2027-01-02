"""Recheck of section 5: own theta functions and sewing.  Central endpoint sum, NS side, residual; what forces the side value.
Uses only formulas displayed in the manuscript.  Nonzero exit on failure."""
import mpmath as m, sys
m.mp.dps = 40; bad = []
def chk(n, c):
    print('  [%s] %s' % ('ok' if c else 'FAIL', n)); bad.append(n) if not c else None
def th(nu, w, T):                                            # theta_nu(w/2 | it), nome exp(-T)
    r = m.exp(-T)
    if nu < 3: return 2*sum(((-1)**n if nu == 1 else 1)*r**((n+.5)**2)*(m.sin if nu == 1 else m.cos)((n+m.mpf(1)/2)*w) for n in range(9))
    return 1+2*sum(((-1)**n if nu == 4 else 1)*r**(n*n)*m.cos(n*w) for n in range(1, 11))
def E(w, T): return 2*th(1, w, T)/(2*sum((-1)**n*(2*n+1)*m.exp(-T*(n+m.mpf(1)/2)**2) for n in range(9)))
def P(nu, T): return th(nu, 0, T)**4/(m.exp(-T/12)*m.qp(m.exp(-2*T)))**12
def FNS(u, p, T):
    R = lambda nu: th(nu, 2*u, T)/th(nu, 0, T)/E(2*u, T)*th(nu, p-u, T)*E(p+u, T)/th(nu, p+u, T)/E(p-u, T)
    return P(4, T)*R(4)-P(3, T)*R(3)
def P2K(u, T, Zn):
    v = m.exp(-2*T)
    return 16*m.nprod(lambda n: ((1+v**n)/(1-v**n))**8, [1, 12])*(-m.cot(u)/2+m.nsum(lambda n: m.sin(2*n*u)*(4*Zn**(2*n)/(1-v**(2*n))-2*v**n/(1-v**n)), [1, 12]))
def sew(M1, M2, q):
    N = m.inverse(M1)*m.matrix([[0, -q], [1, 0]])*M2; T = m.acosh(abs(N[0, 0]+N[1, 1])/2/m.sqrt(m.det(N)))
    a, b, c = N[1, 0], N[1, 1]-N[0, 0], -N[0, 1]; r = m.sqrt(b*b-4*a*c); zs = sorted([(-b+r)/2/a, (-b-r)/2/a])
    return T, 2*m.atan(m.sqrt(-zs[0]*zs[1])) if False else m.re(-1j*m.log((1j-zs[1])/(1j-zs[0]))), zs
print('identity behind the side value')
T = m.mpf(4)
c = [FNS(u, m.mpf('.9'), T)*2*m.sin(u) for u in (m.mpf(10)**-4, m.mpf(10)**-6)]
chk('2 sin u F_NS -> P4-P3 = -P2 as u -> 0', abs(c[1]+P(2, T)) < 1e-3 and abs(P(3, T)-P(4, T)-P(2, T)) < 1e-25)
k = [(FNS(u, m.mpf('.9'), T)-P2K(u, T, m.mpf('.5')*m.exp(-T)*0+m.exp(-T)))*1 for u in (m.mpf(10)**-3, m.mpf(10)**-5)]
print('     F_NS + (-P2 K) at u=1e-3, 1e-5:', m.nstr(k[0], 8), m.nstr(k[1], 8), '(each part alone is', m.nstr(8/m.mpf(10)**-5, 4), ')')
chk('the 1/u part cancels between Ramond and NS', abs(k[1]) < 50)
def run(al, lam):
    L = m.mpf(al)*lam; be = 1/(2*L); rr = m.mpf(lam)/al; x = 2*m.atan(be)
    f = (4*L**2-3)/(8*L**2)
    C1 = m.matrix([[al*L, al*L*be], [-be-L*f, 1-L*f*be]]); C2 = m.matrix([[al*L, -al*L*be], [be+L*f, 1-L*f*be]])
    S1 = m.matrix([[2*al, 2*al*be], [-1, 3*be]]); S2 = m.matrix([[2*al, -2*al*be], [1, 3*be]])
    def dT(M, q): h = q*m.mpf(10)**-12; return (sew(*M, q+h)[0]-sew(*M, q-h)[0])/2/h
    def cen(q):
        q = m.mpf(q); T, u, zs = sew(C1, C2, q); b = m.tan(u/2); Zn = (be-b)/(be+b)
        return -P2K(u, T, Zn)*dT((C1, C2), q)+8*m.cot(x)/(2*q)
    def nsc(q):
        T, u, zs = sew(S1, S2, q); p = 2*m.atan(m.tan(u/2)/(m.sqrt(3)*be)); return T, FNS(u, p, T)
    F0 = nsc(m.mpf(10)**-24)[1]
    def sid(q): q = m.mpf(q); return nsc(q)[1]*dT((S1, S2), q)+F0/(2*q)
    gl = lambda g: m.quad(g, [0, 1], method='gauss-legendre', maxdegree=3)
    return rr, -2*gl(cen)/rr, -2*gl(sid)/rr
print('numbers')
for al, lam, want in ((640, 640, (140.0017517, -140.0026567)), (400, 1600, None), (1600, 400, None)):
    rr, c, d = run(al, lam); res = (c+d)
    print('     alpha=%d lambda=%d: endpoint/r %s side/r %s ; residual/r %s ; residual*alpha^2 %s ; (residual/r)*alpha^2 %s'
          % (al, lam, m.nstr(c, 10), m.nstr(d, 10), m.nstr(res, 6), m.nstr(res*rr*al**2, 6), m.nstr(res*al**2, 6)))
    chk('residual itself (not in units of r) is -371/alpha^2', abs(res*rr*al**2+371) < 1)
    if want: chk('quoted numbers', abs(c-want[0]) < 2e-7 and abs(d-want[1]) < 2e-7)
print('FAIL: %s' % bad if bad else 'PASS'); sys.exit(1 if bad else 0)
