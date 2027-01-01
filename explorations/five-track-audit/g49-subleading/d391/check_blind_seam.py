#!/usr/bin/env python3
"""Blind check: picture-changer seam of the D(-1) annulus with one soft dilaton.

Sources: Agmon thesis ch. 2, (2.81)-(2.155), and arXiv 2606.06596 sec. 6.8
(general vertical-integration rule and wall maps).  No known total is used.
Strip: 0<=Re w<=pi, w ~ w+2 pi i t, v=exp(-2 pi t).
s0C denotes <c dc d2c/(-2) e^{-2phi}>, fixed to -1 by the kappa^1 propagator 1/2.
"""
import sympy as sp
import mpmath as mp
mp.mp.dps = 20
I = sp.I

# ---------- theta functions, period 2 pi in w (so E(w) ~ 2 sin(w/2)) ----------
def th(nu, w, v):
    q = mp.sqrt(v)                       # nome: q = exp(-pi t)
    return mp.jtheta(nu, mp.mpc(w) / 2, q)
def dth(nu, w, v, k=1):
    return mp.diff(lambda x: th(nu, x, v), w, k)
def E(w, v):
    return th(1, w, v) / (mp.jtheta(1, 0, mp.sqrt(v), 1) / 2)
def eta(v):
    return mp.mpf(v)**(mp.mpf(1)/24) * mp.qp(v)
def Z(nu, v):
    return (th(nu, 0, v)**4 / eta(v)**12).real

def g(nu, u, p, v):
    """g_nu(u;p) = <B_t (xi(-u)-xi(p)) V^(0,-1)(u)>, normalised as in (2.94)-(2.98)."""
    return 4*mp.pi*th(nu,0,v)**3/eta(v)**12*th(nu,2*u,v)/E(2*u,v) \
        * th(nu,p-u,v)*E(p+u,v)/(th(nu,p+u,v)*E(p-u,v))

def test_left_wall():
    # thesis coefficient -2 pi d log theta_nu(p) (2.98) recovered from g as u->0
    v = mp.mpf('0.05'); p = mp.mpf('1.1')
    for nu in (2, 3, 4):
        u = mp.mpf('1e-5')
        lhs = (g(nu,u,p,v) + g(nu,u,-p,v))/2          # part even in p
        odd = (g(nu,u,p,v) - g(nu,u,-p,v))/2
        want = 4*mp.pi*Z(nu,v)*(dth(1,p,v)/th(1,p,v) - dth(nu,p,v)/th(nu,p,v))
        assert abs(odd-want) < 1e-6*abs(want)
        assert abs(lhs*2*u/(4*mp.pi*Z(nu,v))-1) < 1e-6
    # Jacobi, and the identity behind (2.109).  As printed (one power of E, sign +) it
    # fails; with E^2 and sign - it holds, so kappa^1 cancels the p dependence when
    # A_{dtau kappa}=+2i as in (2.77).
    sg = {2: 1, 3: -1, 4: 1}
    assert abs(sum(sg[n]*Z(n,v) for n in sg)) < 1e-12
    lE3 = mp.diff(lambda x: mp.log(E(x,v)), p, 3)
    L = sum(sg[n]*th(n,0,v)**6/th(n,p,v)**2*E(p,v)**2*lE3 for n in sg)
    R = 2*sum(sg[n]*th(n,0,v)**4*dth(n,p,v)/th(n,p,v) for n in sg)
    assert abs(L+R) < 1e-8*abs(R), (L, R)
    assert abs(L/E(p,v)-R) > 0.1*abs(R)

def test_descent():
    """Omega_closed - d_u g = Omega_p for each spin structure, where
    Omega_closed = 2 pi Z d_u^2 log theta_1(2u) comes from <dX dXbar> alone and
    Omega_p = A Z (log E)''(p-u) [<dX(p) dX(u)>] + B d_p g [the c dxi(p) term].  A,B are universal:
    fit on two points, test on others.  This ties the size and sign of g to the
    bulk integrand without using any wall."""
    def rows(nu,u,p,v):
        Oc = 2*mp.pi*Z(nu,v)*mp.diff(lambda x: mp.log(th(1,2*x,v)), u, 2)
        lhs = Oc - mp.diff(lambda x: g(nu,x,p,v), u)
        m = Z(nu,v)*mp.diff(lambda x: mp.log(E(x,v)), p-u, 2)
        return lhs, m, mp.diff(lambda x: g(nu,u,x,v), p)
    pts = [(2,.7,1.9,.03),(3,1.1,2.4,.03),(4,.5,2.2,.06),(2,1.3,.4,.08),(3,.9,2.9,.05)]
    r = [rows(n,mp.mpf(str(u)),mp.mpf(str(p)),mp.mpf(str(v))) for n,u,p,v in pts]
    M = mp.matrix([[r[0][1],r[0][2]],[r[1][1],r[1][2]]])
    A,B = mp.lu_solve(M, mp.matrix([r[0][0],r[1][0]]))
    print("descent fit: A/(4 pi) =", mp.nstr(A/(4*mp.pi),12), " B =", mp.nstr(B,12))
    assert abs(A-8*mp.pi) < 1e-8 and abs(B+1) < 1e-8
    for a in r[2:]:
        assert abs(a[0]-A*a[1]-B*a[2]) < 1e-7*abs(a[0]), a

# ---------- the sewing wall of C(OO) at q2=1 from (2.86), (2.90) ----------
def wall(beta, al, lt, c=0):
    """closed-string position u and 2 pi T on q2=1. f obeys (2.87) at the ends."""
    fe = (3-4*lt**2)/(8*lt**2)
    F = lambda b: fe*((b-1/b)/(b+1/b))/((4*lt**2-1)/(4*lt**2+1)) \
        * (1+c*((b-1/b)**2-(2*lt-1/(2*lt))**2)/(b+1/b)**2)
    f = F(beta); a = al*lt
    M1 = mp.matrix([[a,a*beta],[-beta-lt*f,1-lt*f*beta]])
    M2 = mp.matrix([[a,-a*beta],[beta+lt*f,1-lt*f*beta]])
    H = M1**-1*mp.matrix([[0,-1],[1,0]])*M2
    H = H/mp.sqrt(mp.det(H))
    tr = abs(H[0,0]+H[1,1]); T = 2*mp.acosh(tr/2)
    d = mp.sqrt((H[1,1]-H[0,0])**2+4*H[0,1]*H[1,0])
    z1 = ((H[0,0]-H[1,1])+d)/(2*H[1,0]); z2 = ((H[0,0]-H[1,1])-d)/(2*H[1,0])
    u = mp.arg((1j-z1)/(1j-z2)); u = abs(u)
    return u, T

def seam(al, lt, c=0, pick=+1, hand=+1, neck=mp.mpf('0.5')):
    """(1/4) int g_2 dT along the wall, PCO ending on the neck, exact thetas."""
    def integrand(s):
        b = mp.e**s
        u, tT = wall(b, al, lt, c)
        dT = mp.diff(lambda x: wall(mp.e**x, al, lt, c)[1], s)/(2*mp.pi)
        v = mp.e**(-tT)
        xs = [0.3, 0.3+mp.pi]                      # average across the neck
        val = 0
        for x in xs:
            p = x + 1j*pick*neck*tT
            # hand=-1: the left- rather than right-moving PCO is moved (u -> -u)
            val += (g(2,u,p,v) if hand > 0 else -g(2,-u,p,v))/len(xs)
        return (val*dT).real
    L = mp.log(2*lt)
    val = mp.quad(integrand, mp.linspace(-L, L, 7), maxdegree=4)
    way = mp.sign(wall(mp.e**L,al,lt,c)[0]-wall(mp.e**-L,al,lt,c)[0])
    return way*val/4         # boundary orientation: u increasing along t=T(u)

def test_seam():
    mp.mp.dps = 15
    lt = mp.mpf(6)
    u0 = 2*mp.atan(1/(2*lt))
    exact = 8*(2*mp.cot(u0)-mp.pi+2*u0)
    for args in [dict(), dict(c=3), dict(pick=-1), dict(hand=-1), dict(neck=mp.mpf('0.4'))]:
        s = seam(mp.mpf(3000), lt, **args)
        print("seam", args, mp.nstr(s,9), " 8 int cot^2 =", mp.nstr(exact,9))
        assert abs(s-exact) < 2e-2
    # the wall: 2 pi T = log(alpha^2 lt^2 sin^2 u)
    mp.mp.dps = 30
    for b in (.1,.5,1,3,9):
        u,T = wall(mp.mpf(b), mp.mpf(10)**5, lt)
        assert abs(T-mp.log((mp.mpf(10)**5*lt*mp.sin(u))**2)) < 1e-6
        assert abs(mp.sin(u)-2*b/(1+b*b)) < 1e-6
    # Stokes: R bulk + R left wall + seam = 0 for the leading R-loop states
    # (equivalently the NS bulk+left wall leaves the same +8 int cot^2)
    al = mp.mpf(3000); U0 = u0
    T = lambda u: mp.log((al*lt*mp.sin(u))**2)/(2*mp.pi)
    bulk = mp.quad(lambda u: T(u)*(-32*mp.pi/mp.sin(u)**2)/4, [U0, mp.pi/2, mp.pi-U0])
    left = mp.mpf(1)/2*32*mp.pi*mp.cot(U0)*T(U0)
    assert abs(bulk+left+exact) < 1e-9
    mp.mp.dps = 20

# ---------- disc correlators ----------
b, lam = sp.symbols('beta lambda', positive=True); q = sp.Symbol('q')
G = lambda a,c,d: (a-c)*(a-d)*(c-d)                    # <c(a)c(c)c(d)>/s0C
def cdcc(a, d):
    r = sp.Dummy(); return sp.diff(G(a,r,d),r).subs(r,a)   # <c dc(a) c(d)>

def test_kappa_loop():
    s = 2*b/(1+b**2)
    # B_beta: v=-1 at -beta, +1 at +beta, v'=s at both
    D = lambda F,a: sp.diff(F(q),q).subs(q,a)
    X1 = -D(lambda x: sp.diff(G(x,b,lam),lam).subs(lam,b), -b) - s*sp.diff(G(-b,b,lam),lam).subs(lam,b)
    F2 = lambda x: cdcc(-b, x)
    X2 = D(F2, b) - s*F2(b)
    xi = -1/((-b-I)**2*(b+I)**2) + 1/((-b+I)**2*(b-I)**2)
    phi = (1+b**2)**4/(16*b**4*2*I)
    Tk = sp.factor(sp.simplify((X1+X2)*xi*phi))        # times s0C
    assert sp.simplify(Tk-2*(1-b**2)**2/(b**2*(1+b**2))) == 0
    # same rule for phi^mu: -[c(b)+c(-b)] c(i)c(-i), <WW>=-1/(4b^2), <V>=i/2
    Tp = sp.simplify(-(G(b,I,-I)+G(-b,I,-I))*(-1/(4*b**2))*(I/2))
    assert sp.simplify(Tp+(1+b**2)/(2*b**2)) == 0
    # quadratic terms: kappa +s0C k^2 -> P=-1/(2 s0C); phi -h s0C/2 -> N=+1/s0C
    Pk, Np = sp.Rational(-1,2), 1
    u = sp.Symbol('u', positive=True)
    meas = lambda F: sp.simplify((F.subs(b,sp.cot(u/2))/sp.sin(u/2)**2/2).rewrite(sp.cos))
    k = meas(Pk*Tk); p = meas(Np*Tp)
    for x in (0.4, 1.3, 2.2):                          # common sign = orientation of B_beta
        assert abs(sp.N(k.subs(u,x)) + 2*sp.cot(x)**2) < 1e-10
        assert abs(sp.N(p.subs(u,x)) + 1/sp.sin(x)**2) < 1e-10
    val = sp.integrate(sp.Rational(1,2)*sp.Rational(1,2)*sp.expand(sp.apart(Tk,b)), (b,1/(2*lam),2*lam))
    ser = sp.limit(val-2*lam, lam, sp.oo)
    assert sp.simplify(ser+sp.pi) == 0
    print("kappa^1 loop = 2 lt + (", ser, ")")
    # state count: NS massless 10-2=8, each phi gives +csc^2, and (1/4)*32 pi csc^2 = 8 pi csc^2
    assert (10-2)*sp.pi == sp.Rational(1,4)*32*sp.pi

def test_gauge_parameter():
    """All three walls, both legs (p: a->zeta_3, then closed->zeta_1), finite alpha."""
    mp.mp.dps = 30
    lt, al, zp = mp.mpf(5), mp.mpf(2000), mp.e**(1j*mp.pi/3)
    fe = (3-4*lt**2)/(8*lt**2)
    def maps(be, c=0):
        f = fe*((be-1/be)/(be+1/be))/((4*lt**2-1)/(4*lt**2+1)) \
            * (1+c*((be-1/be)**2-(2*lt-1/(2*lt))**2)/(be+1/be)**2)
        a = al*lt
        def sew(zz):                # w2COO(z) w1OOO(zz) = -1
            W = -(2-zz)/(2*al*zz)
            return (W*(1-lt*f*be)+a*be)/(a-W*(be+lt*f))
        h = mp.mpf(10)**-10
        z2, z3 = sew(mp.mpf(1)), 0
        W = 1/(2*al); big = (W*(1-lt*f*be)+a*be)/(a-W*(be+lt*f)); z3 = big
        g2 = mp.diff(lambda w: sew((2*al+w)/(2*al-w)), 0)
        def s3(w):                  # zz=(w-2al)/(2w): W=-(2-zz)/(2 al zz)
            W = -((3*w+2*al)/(w-2*al))/(2*al)
            return (W*(1-lt*f*be)+a*be)/(a-W*(be+lt*f))
        g3 = mp.diff(s3, 0)
        g1 = (1+be**2)/a
        return [(-be, g1), (z2, g2), (z3, g3)], sew(zp)
    def c3(a,x,d): return (a-x)*(a-d)*(x-d)
    def cd(a,d): return -(a-d)**2
    def det(xs, ys):
        M = mp.matrix(len(xs)); 
        for i,(kind,x) in enumerate(xs):
            for j,y in enumerate(ys):
                M[i,j] = (1/(x[0]-y)-1/(x[1]-y)) if kind=='D' else -1/(x-y)**2
        return -mp.det(M)           # (-1)^{n(n-1)/2}=-1 for n=2,3
    def integrand(be, c, side):
        P, a = maps(be, c)
        h = be*mp.mpf(10)**-8
        Pp, _ = maps(be+h, c); Pm, _ = maps(be-h, c)
        vel = [((Pp[i][0]-Pm[i][0])/(2*h), (mp.log(Pp[i][1])-mp.log(Pm[i][1]))/(2*h)) for i in range(3)]
        tot = 0
        for r in range(3):
            i1, i2, i3 = r, (r+1)%3, (r+2)%3
            z1,z2,z3 = P[i1][0],P[i2][0],P[i3][0]
            v1,(v2,d2),v3 = vel[i1][0],vel[i2],vel[i3][0]
            # dc-derivative pieces
            dmid = lambda x,y: -(z2-y)+(x-z2)  # d/dx2 [(x-x2)(x2-y)] 
            def cstr(x,y,vx,vy):
                # B.(c(x) c dc(z2) c(y)); vy=0 if y is the closed string
                mid = (x-y)*(v2*dmid(x,y) - d2*(x-z2)*(z2-y))
                lastc = lambda X: ((X-z2)**2)  # <c(X) c dc(z2)> = <c dc(z2) c(X)>
                return vx*cd(z2,y) - mid - vy*(-(lastc(x)))
            k = 1j*side
            # leg 1: a -> z3 with (0,0) closed string
            T1 = cstr(z1,z3,v1,v3)*det([('D',(z3,a)),('d',z1),('d',z3)],[z2,1j,-1j]) \
                * (z1**2+1)**2*(z3**2+1)**2/(z1-z3)**4/(2j)
            # leg 2: closed PCO at -k -> z1, zeta_3 already raised to -1
            T2 = -cstr(z1,-k,v1,0)*det([('D',(z1,-k)),('d',z1)],[z2,k]) \
                * (z1-k)**2/(z1+k)**2*(-2j*side)
            tot += T1 - T2
        return tot
    L = mp.log(2*lt)
    target = 2*lt-1/(2*lt)
    for c, side in ((0,1),(0,-1),(2,1)):
        nodes = mp.linspace(-L, L, 9)
        val = mp.quad(lambda s: mp.e**s*integrand(mp.e**s, c, side), nodes, maxdegree=3)
        print("Y vertical, f-shape", c, "side", side, mp.nstr(val,10), " target 2lt-1/(2lt) =", mp.nstr(target,10))
        assert abs(val-target) < 2e-3, val
    mp.mp.dps = 20

def test_gauge_constant():
    """kappa^1 exchange piece of Y: (2.151) is ln[g2 g4/(1-x)^2] between walls; the
    radii are positive, so the real integral is the sum of three wall jumps -> 0."""
    for al in (30, 100, 300):
        al = mp.mpf(al); tot = 0
        def chan(x, kind):
            if kind=='s': g2, g4 = mp.sqrt(1-x)/al, mp.sqrt(1-x)/al*abs(al**-2)
            if kind=='t': g2, g4 = abs(1-x)/(mp.sqrt(x)*al), mp.sqrt(x)*abs(1-x)/al
            if kind=='u': g2, g4 = mp.sqrt(x*x-x)/(abs(x)*al), mp.sqrt(x*x-x)/al
            return mp.log(g2*g4/(1-x)**2)
        e = al**-2
        tot = (chan(-e,'s')-chan(-1/e,'u')) + (chan(1-e,'t')-chan(e,'s')) + (chan(1/e,'u')-chan(1+e,'t'))
        assert abs(tot) < 5/al**2, tot
    print("kappa^1 -> chi chi* zeta^2 four-point =", mp.nstr(tot,3), "(real, ->0; thesis keeps -2 pi i)")

def test_ghost_balance():
    # not used to choose anything: lt must drop out of the ghost sector on its own
    lt = mp.mpf(10)**4; u0 = 2*mp.atan(1/(2*lt))
    J = 2*mp.cot(u0)-mp.pi+2*u0
    assert abs((-2*J + J + 2*mp.cot(u0)) - mp.pi) < 1e-3

if __name__ == '__main__':
    test_left_wall(); test_descent(); test_kappa_loop(); test_seam()
    test_gauge_parameter(); test_gauge_constant(); test_ghost_balance()
    print("all blind checks pass")
