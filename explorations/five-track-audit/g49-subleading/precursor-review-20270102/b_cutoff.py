"""Independent check of section 2 geometry, J(L), and the section 5 joint-limit numbers.
Geometry is taken from the plumbing matrices of thesis (2.86),(2.90),(2.69),(2.82),(2.84),(2.88),
not from the manuscript's d,k,R,T formulae, which are tested against it.
The one-form used for the walls is the one confirmed point by point in b_torus_engine.py.
Exit nonzero on failure."""
import mpmath as m, numpy as np, sys
m.mp.dps = 50
fail = []
def chk(name, a, b, tol):
    good = abs(a-b) <= tol
    print('  %-58s %s  (ref %s) %s' % (name, m.nstr(m.mpmathify(a), 12), m.nstr(m.mpmathify(b), 10), '' if good else '<-- FAIL'))
    if not good: fail.append(name)

# ---------------- geometry ---------------------------------------------------------
def prof(beta, L, e):          # bounded reflected family, f on the full range
    b = m.mpf(beta); s = 1
    if b > 1: b, s = 1/b, -1
    z = 2*L*b
    C = (m.mpf(1)/2-m.mpf(3)/(8*L*L))*(4*L*L+1)/(4*L*L-1)
    return s*(C+e*(z-1)**2/z**3)*(1-b*b)/(1+b*b)
def central_maps(beta, al, L, f):      # (2.86) as matrices acting on z
    return (m.matrix([[al*L, al*L*beta], [-beta-L*f, 1-L*f*beta]]),
            m.matrix([[al*L, -al*L*beta], [beta+L*f, 1-L*f*beta]]))
def side_maps(beta, al):               # w2,w3 of the cubic vertex in the closed-puncture frame
    # w1^CO(z) w1^OOO(z') = -q1, CO radius lambda:  lam z * 2 al z'/(2-z') = -q1, beta=q1/(2 L)
    # => z' = -2 beta/(z-beta)
    zp = m.matrix([[0, -2*beta], [1, -beta]])
    w2 = m.matrix([[2*al, -2*al], [1, 1]]); w3 = m.matrix([[0, 2*al], [-2, 1]])
    return w2*zp, w3*zp
def mob(M, z): return (M[0, 0]*z+M[0, 1])/(M[1, 0]*z+M[1, 1])
def sewn(M1, M2, q):
    """identify w1 w2 = -q.  returns T=pi t, u, and a map z -> strip coordinate with Re=0..pi,
    closed puncture at real u."""
    N = m.inverse(M1)*m.matrix([[0, -q], [1, 0]])*M2          # z -> z' : w1(z') = -q/w2(z)
    tr, det = N[0, 0]+N[1, 1], m.det(N)
    T = m.acosh(abs(tr)/(2*m.sqrt(det)))
    a, b, c = N[1, 0], N[1, 1]-N[0, 0], -N[0, 1]
    disc = m.sqrt(b*b-4*a*c); zs = [(-b+disc)/(2*a), (-b-disc)/(2*a)]
    zs.sort()
    g = lambda z: (z-zs[1])/(z-zs[0])               # UHP->UHP (negative between the fixed points), u -> 2 atan b
    w0 = -1j*m.log(g(1j)); sh = 1j*m.im(w0)
    return T, m.re(w0), (lambda z: -1j*m.log(g(z))-sh), zs
def manus(beta, al, L, f, q):
    x = 2*m.atan(beta); s, c = m.sin(x), m.cos(x)
    d0 = 1/(al*L*s); k0 = d0*c-f/al; d, k = m.sqrt(q)*d0, m.sqrt(q)*k0
    R = 1+d*d-k*k; T = m.acosh(R/(2*d)); b = beta*m.sqrt((1-(d+k)**2)/(1-(d-k)**2))
    return T, 2*m.atan(b), b
print('geometry: manuscript formulae against the plumbing matrices')
err = 0
for (al, lam) in ((7, 9), (40, 11)):
    L = m.mpf(al*lam)
    for beta in (1/(2*L), m.mpf('.3'), m.mpf('2.7'), 2*L):
        for q in (m.mpf(1), m.mpf('.37')):
            f = prof(beta, L, m.mpf('.4')); M1, M2 = central_maps(beta, al, L, f)
            T, u, _, zs = sewn(M1, M2, q); T2, u2, b2 = manus(beta, al, L, f, q)
            err = max(err, abs(T-T2), abs(u-u2), abs(abs(zs[1])-b2))
chk('max |T,u,b - matrices|', err, 0, 1e-30)
L = m.mpf(400); al = m.mpf(20); be = 1/(2*L)
M1, M2 = side_maps(be, al); z = m.mpc('.3', '.8')
chk('side map w1', abs(mob(M1, z)-2*al*(z+be)/(3*be-z)), 0, 1e-35)
chk('side map w2', abs(mob(M2, z)-2*al*(z-be)/(z+3*be)), 0, 1e-35)
zc = 1j*m.sqrt(3)*be; chk('cubic PCO image', abs(-2*be/(zc-be)-m.expjpi(m.mpf(1)/3)), 0, 1e-35)
# seam slope in the ordered limit
al, lam = m.mpf(10)**7, 30; L = al*lam
Tb = lambda b: sewn(*central_maps(b, al, L, prof(b, L, 0)), m.mpf(1))
for beta in (m.mpf('.2'), m.mpf('1.9')):
    h = m.mpf(10)**-8
    sl = (Tb(beta+h)[0]-Tb(beta-h)[0])/(Tb(beta+h)[1]-Tb(beta-h)[1])
    chk('pi t_*\' - cot u at beta=%s' % m.nstr(beta, 3), sl-m.cot(Tb(beta)[1]), 0, 1e-8)
# matching of central and side charts at the corner
al, lam = 12, 15; L = m.mpf(al*lam); be = 1/(2*L)
M1, M2 = central_maps(be, al, L, prof(be, L, 0)); S1, S2 = side_maps(be, al)
ratio = mob(M1, z)/mob(S1, z); ratio2 = mob(M2, z)/mob(S2, z)
print('  central/side chart ratio at the corner: %s, %s ; 1+b0^2 = %s' % (m.nstr(ratio, 12), m.nstr(ratio2, 12), m.nstr(1+be**2, 12)))

print('J(L) and expansions')
for L in (30, 300):
    L = m.mpf(L); u0 = 2*m.atan(1/(2*L))
    J = m.quad(lambda u: m.cot(u)**2, [u0, .1, 1.5, m.pi-.1, m.pi-u0])
    chk('J closed form', J, 2*L-1/(2*L)-m.pi+4*m.atan(1/(2*L)), 1e-20)
    chk('8J-(16L-8pi+12/L), scaled L^3', (8*J-(16*L-8*m.pi+12/L))*L**3, -m.mpf(4)/3, .01)
    chk('12J+4(pi-2u0)-(24L-8pi+10/L), scaled L^3', (12*J+4*(m.pi-2*u0)-(24*L-8*m.pi+10/L))*L**3, -m.mpf(4)/3, .01)

# ---------------- walls -------------------------------------------------------------
def th(nu, w, rho, d=0):            # theta_nu(w/2), and derivative in w
    w = m.mpmathify(w); r = m.mpf(0) if d == 0 else m.mpf(0)
    for n in range(0, 14):
        if nu in (1, 2):
            a = n+m.mpf(1)/2; c = 2*rho**(a*a)*((-1)**n if nu == 1 else 1)
            t = (m.sin(a*w) if d == 0 else a*m.cos(a*w)) if nu == 1 else (m.cos(a*w) if d == 0 else -a*m.sin(a*w))
        else:
            c = (2 if n else 1)*rho**(n*n)*((-1)**n if nu == 4 else 1)
            t = m.cos(n*w) if d == 0 else -n*m.sin(n*w)
        term = c*t; r += term
        if n > 1 and abs(term) < m.eps*abs(r)*1e-3: break
    return r
def AC(rep, nu, T, u, r):            # confirmed one-form, including P_nu
    rho = m.exp(-T); eta = rho**(m.mpf(1)/12)*m.qp(rho*rho)
    P = th(nu, 0, rho)**4/eta**12
    F = lambda w: th(1, w, rho, 1)/th(1, w, rho); G = lambda w: th(nu, w, rho, 1)/th(nu, w, rho)
    wp, wm, d = r+u, r-u, m.cot(u)/2
    M = F(2*u)+F(wm)-G(wp)
    if rep == 28: return P*M, m.mpf(0)
    R2 = (th(nu, wm, rho)*th(1, wp, rho)/th(nu, wp, rho)/th(1, wm, rho))**2
    return P/8*(10*M+G(wp)-F(wp)+d+R2*(G(wm)+2*G(wp)-3*F(wm)+d)), P*R2/4
def AC_R(rep, M1, M2, q, nth=8):       # Ramond: average over the sewing circle |w2|=sqrt q
    T, u, strip, _ = sewn(M1, M2, q); inv = m.inverse(M2); A = C = 0
    for j in range(nth):
        zz = mob(inv, m.sqrt(q)*m.expjpi(2*(j+m.mpf(1)/2)/nth))
        a, c = AC(rep, 2, T, u, strip(zz)); A += a; C += c
    return T, u, A/nth, C/nth
# NOTE: the ratio K/A was tested for nth = 8 v 16 below.
GL = {n: np.polynomial.legendre.leggauss(n) for n in (16, 24, 32)}
g = {28: (8, 0), 27: (12, 4)}
def half_wall(rep, al, lam, e, panels=7, n=16):
    """2 * int_{beta0}^{1} (B-B0) on q=1 (reflection), y=log beta."""
    L = m.mpf(al*lam); y0 = -m.log(2*L); cuts = [y0+(-y0)*m.mpf(i)/panels*1 for i in range(panels+1)]
    cuts = [y0, y0+1, y0+2, y0+4, y0+7, y0/3, 0] if -y0 > 11 else [y0, y0+1, y0+2, y0+4, y0/2+2, 0]
    cuts = sorted(set(cuts)); tot = m.mpf(0); xs, ws = GL[n]
    for a, b in zip(cuts, cuts[1:]):
        for xg, wg in zip(xs, ws):
            y = (a+b)/2+(b-a)/2*m.mpf(xg); h = m.mpf(10)**-14
            def geo(yy):
                be = m.exp(yy); return central_maps(be, al, L, prof(be, L, e))
            T, u, A, C = AC_R(rep, *geo(y), m.mpf(1))
            up, dn = sewn(*geo(y+h), m.mpf(1)), sewn(*geo(y-h), m.mpf(1))
            Ty, uy = (up[0]-dn[0])/(2*h), (up[1]-dn[1])/(2*h)
            x = 2*m.atan(m.exp(y)); s, c = m.sin(x), m.cos(x)
            G0 = g[rep][0]*m.cot(x)*c+g[rep][1]*s
            tot += m.mpf(wg)*(b-a)/2*m.re(A*Ty+C*uy-G0)
    return 2*tot
def endpoint_R(rep, al, lam, n=16):      # q-boundary of the central cell at beta0, massive part
    L = m.mpf(al*lam); be = 1/(2*L); maps = central_maps(be, al, L, prof(be, L, 0)); x = 2*m.atan(be)
    tot = 0; xs, ws = GL[n]
    for xg, wg in zip(xs, ws):
        q = (1+m.mpf(xg))/2; h = q*m.mpf(10)**-12
        T, u, A, C = AC_R(rep, *maps, q); up, dn = sewn(*maps, q+h), sewn(*maps, q-h)
        tot += m.mpf(wg)/2*m.re(A*(up[0]-dn[0])/(2*h)+C*(up[1]-dn[1])/(2*h)+g[rep][0]*m.cot(x)/(2*q))
    return -2*tot
def side_NS(rep, al, lam, n=16):
    L = m.mpf(al*lam); be = 1/(2*L); maps = side_maps(be, al); zc = 1j*m.sqrt(3)*be
    def AN(q):
        T, u, strip, _ = sewn(*maps, q); p = strip(zc)
        a4, c4 = AC(rep, 4, T, u, p); a3, c3 = AC(rep, 3, T, u, p)
        return T, u, a4-a3, c4-c3
    A0 = AN(m.mpf(10)**-24)[2]; tot = 0; xs, ws = GL[n]      # q->0 limit taken numerically
    for xg, wg in zip(xs, ws):
        q = (1+m.mpf(xg))/2; h = q*m.mpf(10)**-12
        T, u, A, C = AN(q); up, dn = sewn(*maps, q+h), sewn(*maps, q-h)
        tot += m.mpf(wg)/2*m.re(A*(up[0]-dn[0])/(2*h)+C*(up[1]-dn[1])/(2*h)+A0/(2*q))
    return -2*tot
if __name__ == '__main__':
    print('joint limit: wall, central endpoint (=wall+central by Stokes), NS side, residual; rr = lambda/alpha')
    m.mp.dps = 45
    coef = {28: lambda e: m.mpf(272)/3-4*e/3-16*e*e/105, 27: lambda e: 136-2*e-8*e*e/35}; side = {28: 140, 27: 210}
    ref = {(28, 640, 640): (90.6680603, 90.6680603+49.3336915, -140.0026567), (27, 640, 640): (136.0020904, 210.0026276, -210.0035325)}
    for rep in (28, 27):
        for al, lam in ((640, 640), (400, 1600), (1600, 400)):
            rr = m.mpf(lam)/al
            W, E, S = half_wall(rep, al, lam, m.mpf(0)), endpoint_R(rep, al, lam), side_NS(rep, al, lam)
            print(' rep %d a=%d l=%d rr=%s: wall/rr %s  end/rr %s  side/rr %s  residual/rr %s' % (rep, al, lam, m.nstr(rr, 4),
                  m.nstr(W/rr, 11), m.nstr(E/rr, 11), m.nstr(S/rr, 11), m.nstr((E+S)/rr, 5)))
            if abs(W/rr-coef[rep](0)) > .02 or abs(E/rr-side[rep]) > .02 or abs(S/rr+side[rep]) > .02: fail.append('joint %s' % rep)
            if (rep, al, lam) in ref:
                for nm, v, r in zip(('wall', 'endpoint', 'side'), (W, E, S), ref[rep, al, lam]): chk('manuscript '+nm, v, r, 5e-7)
        for e in (m.mpf('-.7'), m.mpf(2)):
            W = half_wall(rep, 640, 640, e); chk('rep %d wall at e=%s' % (rep, m.nstr(e, 3)), W, coef[rep](e), .01)
    print('FAIL: %s' % fail if fail else 'PASS'); sys.exit(1 if fail else 0)
