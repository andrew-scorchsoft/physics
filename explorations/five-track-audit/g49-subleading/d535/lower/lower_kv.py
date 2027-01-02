#!/usr/bin/env python3
"""Full lower disk L4[X0 K_v]: fast bosonised evaluator and chart integration.

Independent of master.py: bc by bosonised products with the two Schiffer rows expanded, eta-xi by an
explicit 3x3 determinant whose Xi column has the double zero (u-y)^2 taken out analytically.
Phase: literal order <B_t X(p) D Y_l X0 [Xi B_q V Y W] mu>, the one in which D531 (1) is <B_t X(p) D Y_l X(a) J O mu>.
"""
import numpy as np
from numpy.polynomial.legendre import leggauss
RD = np.longdouble; CD = np.clongdouble
class Q:
    """ring with e1^2=e2^2=0 (one nilpotent per PCO split)"""
    __slots__ = ('a', 'b', 'c', 'd'); __array_priority__ = 1e5
    def __init__(s, a, b=0, c=0, d=0): s.a, s.b, s.c, s.d = a, b, c, d
    @staticmethod
    def l(x): return x if isinstance(x, Q) else Q(x)
    def __add__(s, o): o = Q.l(o); return Q(s.a+o.a, s.b+o.b, s.c+o.c, s.d+o.d)
    __radd__ = __add__
    def __neg__(s): return Q(-s.a, -s.b, -s.c, -s.d)
    def __sub__(s, o): return s+(-Q.l(o))
    def __rsub__(s, o): return Q.l(o)-s
    def __mul__(s, o):
        o = Q.l(o); return Q(s.a*o.a, s.a*o.b+s.b*o.a, s.a*o.c+s.c*o.a, s.a*o.d+s.d*o.a+s.b*o.c+s.c*o.b)
    __rmul__ = __mul__
    def inv(s):
        i = 1/s.a; b, c = -s.b*i, -s.c*i; return Q(i, b*i, c*i, (-s.d*i+2*b*c)*i)
    def __truediv__(s, o): return s*Q.l(o).inv()
    def __rtruediv__(s, o): return Q.l(o)*s.inv()
    def __pow__(s, n):
        r = s
        for _ in range(n-1): r = r*s
        return r

def kernel(z, y, x, u, l, a, p, wq, vt, r=None, d=0):
    """<B_t X(p) D(d) Y(l) X(a) Xi(u,y) B_q V(z)Y(y)W(x) mu(r)>, both X in the +2 branch.
    wq=(z',y') ; vt = dict of Schiffer values at d, dd(=v'(d)), l,z,y,x,(r). r=None: mu at infinity."""
    a1, A = Q(a, 1), Q(a, 2); p1, P = Q(p, 0, 1), Q(p, 0, 2)
    cs = ['d', 'dd', 'l', 'z', 'y', 'x']+([] if r is None else ['r'])
    pos = dict(d=d, l=l, z=z, y=y, x=x, r=r)
    wd = dict(z=wq[0], y=wq[1])
    # bosonised <b_p b_a c...>, D double insertion = d/dd' of second factor
    fa = {k: 1/(a1-pos[k]) for k in cs if k != 'dd'}; fp = {k: 1/(p1-pos[k]) for k in cs if k != 'dd'}
    def boson(keep):
        pl = [k for k in keep if k != 'dd']; out = 1
        if 'd' in keep and 'dd' in keep:      # c(d)dc(d): (d-d') -> -1 after derivative, others doubled
            for k in pl:
                if k != 'd': out = out*(d-pos[k])**2
            out = -out
            for i in range(len(pl)):
                for j in range(i+1, len(pl)):
                    if pl[i] != 'd': out = out*(pos[pl[i]]-pos[pl[j]])
            g = (p1-a1)*out*fa['d']*fp['d']
            for k in pl: g = g*fa[k]*fp[k]
            return g
        # if only 'd' present drop derivative; if only 'dd', differentiate the product
        if 'dd' in keep:
            rest = pl; out = 1
            for k in rest: out = out*(d-pos[k])
            lg = sum((1/(d-pos[k]) for k in rest), 0)+fa['d']+fp['d']
            for i in range(len(rest)):
                for j in range(i+1, len(rest)): out = out*(pos[rest[i]]-pos[rest[j]])
            g = (p1-a1)*out*fa['d']*fp['d']*lg
            for k in rest: g = g*fa[k]*fp[k]
            return g
        for i in range(len(pl)):
            for j in range(i+1, len(pl)): out = out*(pos[pl[i]]-pos[pl[j]])
        g = (p1-a1)*out
        for k in pl: g = g*fa[k]*fp[k]
        return g
    bc = 0; nc = len(cs)
    # B_t B_q b_p b_a c...c : expand rows 1,2
    for i in range(nc):
        for j in range(i+1, nc):
            co = vt.get(cs[i], 0)*wd.get(cs[j], 0)-vt.get(cs[j], 0)*wd.get(cs[i], 0)
            if np.isscalar(co) and co == 0: continue
            keep = [cs[k] for k in range(nc) if k not in (i, j)]
            # literal: B_t B_q b b C; B's anticommute past two b's: +; B_q removes j: (-1)^j, B_t removes i<j: (-1)^i
            # <B_t B_q C> = v_i w_j * sign with c_i moved first: (-1)^(i) then c_j: (-1)^(j-1); B_q adjacent -> order (c_j c_i) => extra -1
            bc = bc+boson(keep)*co*((-1)**(i+j))
    # r=None: the mu column gives prod_{4 kept}(c_k-r)/prod_2(b-r) -> +r^2, so nothing to restore.
    bc = -bc      # zero-mode normalisation <c1c2c3>=Vandermonde(1,w,w^2), as in master.py
    # eta rows (P, d, A) ; xi columns literal (dxi_l, Xi, dxi_y); Xi column with double zero
    def row(e): e1 = 1/(e-l); e2 = 1/(e-y); return (e1*e1, (1/(e-u))*e2*e2, e2*e2)
    M = [row(P), row(d*Q(1)), row(A)]
    dt = (M[0][0]*(M[1][1]*M[2][2]-M[1][2]*M[2][1])-M[0][1]*(M[1][0]*M[2][2]-M[1][2]*M[2][0])
          + M[0][2]*(M[1][0]*M[2][1]-M[1][1]*M[2][0]))*(u-y)**2
    ph = (a1-z)*(a1-x)**2*(a1-l)**4*(a1-y)**4*(p1-z)*(p1-x)**2*(p1-l)**4*(p1-y)**4/(a1-p1)**4
    ph = ph/((z-x)*(l-z)*(l-x)**2*(y-z)*(y-x)**2*(l-y)**4)
    if r is not None: ph = ph*(a1-r)*(p1-r)/((z-r)*(x-r)*(l-r)*(y-r))
    return SIGN*(bc*dt*ph).d/16
SIGN = -1     # Koszul permutation (+1, counted in check_kv_fixtures.py) times (-1)^{3*2/2} of the eta^3 xi^3 determinant

# ------------------------------------------------------------------ geometry: matrices and t-derivatives
def mul(g, h):
    """product of (matrix, d matrix)"""
    def m(a, b): return [[a[i][0]*b[0][j]+a[i][1]*b[1][j] for j in (0, 1)] for i in (0, 1)]
    A, dA = g; B, dB = h; x, y = m(dA, B), m(A, dB)
    return m(A, B), [[x[i][j]+y[i][j] for j in (0, 1)] for i in (0, 1)]
K0 = [[0, 0], [0, 0]]
def act(g, w):
    (a, b), (c, d) = g[0]; (ap, bp), (cp, dp) = g[1]; n = a*w+b; e = c*w+d
    return n/e, ((ap*w+bp)*e-n*(cp*w+dp))/e**2
def dlogrho(g):
    """d/dt log f'(0), f'(0)=det/d^2"""
    (a, b), (c, d) = g[0]; (ap, bp), (cp, dp) = g[1]; D = a*d-b*c
    return (ap*d+a*dp-bp*c-b*cp)/D-2*dp/d
def germs(part, t, al):
    """local maps of the legs at 0,t,1 and the ordinary PCO placement function"""
    al = RD(al); r0 = 1/(4*al*al); t0 = 4*r0/(1+r0)**2
    f1 = ([[2, 0], [1, 2*al]], K0); f2 = ([[1, 2*al], [-1, 2*al]], K0); f3 = ([[1, -2*al], [2, 0]], K0)
    if part == 'C':
        C = (1+r0)/(al*(1-r0)); dg = 1/(al*(4*al*al-1)); s = (1-2*t)/(1-2*t0); ds = -2/(1-2*t0)
        b = [C/2+dg*s, C*(2*t-1)/2-dg*s, -C/2+dg*s]; db = [dg*ds, C-dg*ds, dg*ds]
        rr = [C*t, C*t*(1-t), C*(1-t)]; dr = [C, C*(1-2*t), -C]; zz = [0, t, 1]; dz = [0, 1, 0]
        gs = [([[rr[i]+zz[i]*b[i], zz[i]], [b[i], 1]], [[dr[i]+dz[i]*b[i]+zz[i]*db[i], dz[i]], [db[i], 0]]) for i in range(3)]
        return gs, lambda k: [-1, 2-t, 2*t/(1+t), t/2][k]
    r = t
    T = ([[1+r, r-1], [1+r, 0]], [[1, 1], [1, 0]])
    TG = ([[0, 4*r], [(1+r)*(r-1), (1+r)**2]], [[0, 4], [2*r, 2*(1+r)]])
    e = [mul(TG, f3), mul(TG, f1), mul(T, f3), mul(T, f1)]
    if part == 'L': return e[:3], lambda k: act(TG, [-1, RD(1)/2, 2][k])[0]
    tl = 4*r/(1+r)**2; MR = ([[1, -tl], [1, 0]], [[0, -4*(1-r)/(1+r)**3], [0, 0]])
    Tp = mul(MR, mul(T, f2)); return [mul(MR, g) for g in e[1:]], lambda w: act(Tp, w)[0]

def upper(side, mirror, q, al, rho):
    al = RD(al); t = 1/(2*al); s = 1j*RD(rho)*mirror
    g = lambda w: side*t+w/(al*al*(1-side*t*w)); dg = lambda w: 1/(al*al*(1-side*t*w)**2)
    return g(s*q), g(-s*q), s*dg(s*q), -s*dg(-s*q), RD(-side*t), RD(side*t)     # z,y,z',y',x,u
def density(word, part, t, side, mirror, q, al, rho, Np=32, Na=32, Ra=.5, center=False, seam='mid'):
    """mean over ordinary PCO placements and over the true X0 circle |w|=Ra around K_v.
    t, q broadcast together; one collar piece without orientation/mirror signs."""
    g, pf = germs(part, t, al); gD, gY = (g[0], g[1]) if word == 1 else (g[1], g[0]); gA = g[2]
    z, y, zq, yq, x, u = upper(side, mirror, q, al, rho)
    d, dd = act(gD, 0); vd = dlogrho(gD)
    pos = {}; vt = {'d': dd, 'dd': vd}
    Y, vt['l'] = act(gY, 0); Z, vt['z'] = act(gA, z); YY, vt['y'] = act(gA, y); X, vt['x'] = act(gA, x); U = act(gA, u)[0]
    (ga, gb), (gc, ge) = gA[0]; D = ga*ge-gb*gc; J = lambda w: D/(gc*w+ge)**2
    wq = (zq*J(z), yq*J(y))
    if part == 'L': ps = [pf(k) for k in range(3)]
    elif part == 'C': ps = [pf(k) for k in range(4)]
    else:
        rad = (1+4*RD(al)**2*t)/2 if seam == 'mid' else 2*RD(al)*t**RD(.5)
        ps = [pf(rad*np.exp(2j*np.pi*(RD(k)+RD(.37))/Np).astype(CD)) for k in range(Np)]
    # shift D to the origin (positive t-dependent translation: velocities shift too)
    was = [0] if center else [Ra*np.exp(2j*np.pi*(RD(k)+RD(.21))/Na).astype(CD) for k in range(Na)]
    vt = {k: (v if k == 'dd' else v-dd) for k, v in vt.items()}; del vt['d']
    # vectorise over the two circles: leading axes (a-phase, p-phase)
    sh = np.broadcast(np.asarray(t), np.asarray(q)).shape
    ex = lambda L: np.stack([np.broadcast_to(np.asarray(v, dtype=CT), sh) for v in L])
    a = ex([act(gA, w)[0]-d for w in was])[:, None]; p = ex([v-d for v in ps])[None]
    c = lambda v: np.broadcast_to(np.asarray(v, dtype=CT), sh)
    f = kernel(c(Z-d), c(YY-d), c(X-d), c(U-d), c(Y-d), a, p, tuple(map(c, wq)), {k: c(v) for k, v in vt.items()})
    return f.mean(axis=(0, 1))
CT = CD       # working complex type (np.complex128 is ~8 times faster and is used only as a cross-check)
def gauss(lo, hi, n):
    g, w = leggauss(n); return RD(lo)+(RD(hi)-RD(lo))*(1+g.astype(RD))/2, (RD(hi)-RD(lo))/2*w.astype(RD)
PIECES = [(s, m) for s in (1, -1) for m in (1, -1)]

def regions(al):
    al = RD(al); r0 = 1/(4*al*al); t0 = 4*r0/(1+r0)**2
    return {'L': (RD(0), r0, 1), 'C': (t0, 1-t0, 1), 'R': (RD(0), r0, -1)}     # right neck: r runs r0 -> 0

def pole(al, rho, nq=24, Na=32, Ra=.5, center=False):
    """retained NS Y/C coefficient P: left density = P/r + regular, per signed collar piece.
    P = -1/4 int dq < c eta(0) X0[Xi B_q V Y W] mu > (literal order) on the r=0 parent cubic, f_A = 1+w/(al(1-w/2al)).
    (X(p)Y_l=1/4 on the pure daughter; B_t c dc = -dlog a_D c ; dlog a_D = dr/r + O(1).)  Checked against
    r*density and the literal master in check_kv_fixtures.py."""
    q, w = gauss(0, 1, nq); al = RD(al); B = 1/(2*al); out = {}
    f = lambda s: 1+s/(al*(1-B*s)); J = lambda s: 1/(al*(1-B*s)**2)
    for s, m in PIECES:
        z, y, zq, yq, x, u = upper(s, m, q, al, rho); tot = 0
        was = [0] if center else [Ra*np.exp(2j*np.pi*(RD(k)+RD(.21))/Na).astype(CD) for k in range(Na)]
        Z, Y, X, U = f(z), f(y), f(x), f(u); v = (zq*J(z), yq*J(y))
        for wa in was:
            a = f(wa); a1, A = Q(a, 1), Q(a, 2)
                    # bc with mu at infinity: <b(a) c0 c c' > (r^2 stripped) = (c0-c)(c0-c')(c-c')/((a-c0)(a-c)(a-c'))*(-1)
            b3 = lambda s, t: (0-s)*(0-t)*(s-t)/(a1*(a1-s)*(a1-t))
            bc = -v[0]*b3(Y, X)+v[1]*b3(Z, X)     # relative order of c_z,c_y removal
            E0 = ((1/(0-U)-1/(0-Y))*(1/(A-Y)**2)-(1/Y**2)*(1/(A-U)-1/(A-Y)))
            ph = (a1-Z)*(a1-X)**2*(a1-Y)**4/((Z-X)*(Y-Z)*(Y-X)**2)
            tot = tot+(bc*E0*ph).b*(-RD(1)/4)
        out[s, m] = s*m*np.sum(w*tot)/len(was)*(-RD(1)/4)
    return out
def integrate(al=3, rho=1/6, nq=16, nt=16, Np=32, Na=24, Ra=.5, seam='mid', center=False, words=(1, 2), sub=None, quad=gauss, parts='LCR'):
    """signed pieces {(word,part,side,mirror): value}; ground subtraction P/r only on L."""
    reg = regions(al); res = {}; P = pole(al, rho, center=center)
    for part in parts:
        lo, hi, o = reg[part]; t, tw = quad(lo, hi, nt); q, qw = quad(0, 1, nq)
        for s, m in PIECES:
            for wd in words:
                f = density(wd, part, t[:, None], s, m, q[None, :], al, rho, Np, Na, Ra, center, seam)
                g = s*m*(f@qw)
                if part == 'L': g = g-P[s, m]/t
                res[wd, part, s, m] = o*np.sum(tw*g)
    return res, P
def table(res):
    for part in [p for p in 'LCR' if (1, p, 1, 1) in res]:
        for s, m in PIECES: print(f'  {part} side{s:+d} mirror{m:+d}  ', *(f'{complex(res[w, part, s, m]):+.13e}' for w in (1, 2)))
        print(f'  {part} subtotal     ', *(f'{complex(sum(res[w, part, s, m] for s, m in PIECES)):+.13e}' for w in (1, 2)))
    T = [complex(sum(v for k, v in res.items() if k[0] == w)) for w in (1, 2)]
    print('  TOTAL word1, word2, word1-word2 =', *(f'{x:+.13e}' for x in (*T, T[0]-T[1]))); return T
