"""Checks behind BLIND-XMAP.md: D(-1) one-dilaton ledger, theta map excluded.

Self-contained. Free-field correlators on the doubled sphere, alpha'=1.
One process, one BLAS thread. Parts marked [analytic] only check arithmetic
of results derived by hand in the report; all others are direct evaluations.
"""
import os
for _v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"
import time
from cmath import sqrt as _cs, exp as _ce
from math import pi, sqrt
import numpy as np
import random

H=1e-5
I=1j; R2=sqrt(2.0); D=10
def dot(a,b): return sum(x*y for x,y in zip(a,b))
def unit(a): return [1.0 if i==a else 0.0 for i in range(D)]
def scale(s,v): return [s*x for x in v]
def add(*vs): return [sum(t) for t in zip(*vs)]
def plus(*ops): return [t for o in ops for t in o]
def sc(s,o): return [(s*c,f) for c,f in o]
def mul(*ops):
    out=[(1.0,[])]
    for o in ops: out=[(c1*c2,f1+f2) for c1,f1 in out for c2,f2 in o if c2!=0]
    return out
def F(t,z,arg=None): return [(1.0,[(t,arg,z)])]
c=lambda z:F('c',z,1)
cdc=lambda z:[(-1.0,[('c',2,z)])]      # c dc = - e^{2 sigma} since c(z)c(w)=(z-w)e^{2s}
b=lambda z:F('c',z,-1)
dxi=lambda z:F('X1',z); xid=lambda a,bb:F('XD',a,bb)   # xi(a)-xi(bb)
eta=lambda z:F('E0',z); deta=lambda z:F('E1',z)
ep=lambda q,z:F('p',z,q)
psi=lambda v,z:F('s',z,v)
dX=lambda v,z:F('d',z,v)
ek=lambda k,z:F('k',z,k)
def der(f,z): return plus(sc(1/(2*H),f(z+H)),sc(-1/(2*H),f(z-H)))
def pco(y):
    G=[]
    for a in range(D):
        u=unit(a); G+=mul(ep(1,y),psi(u,y),sc(R2,dX(u,y)))
    return plus(mul(c(y),dxi(y)),G,mul(b(y),ep(2,y),deta(y)),der(lambda w: mul(b(w),ep(2,w),eta(w)),y))
GR={'c':0,'X1':1,'XD':1,'E0':1,'E1':1,'p':2,'s':3}
def isodd(f):
    t=f[0]
    if t in('c','p'): return abs(f[1])%2==1
    return t in('X1','XD','E0','E1','s')
def cxe(x,e):
    w=e[2]; t=x[0]
    if t=='X1':
        d=x[2]-w
        return -1/d**2 if e[0]=='E0' else -2/d**3
    a,bb=x[2],x[1]
    if e[0]=='E0': return 1/(a-w)-1/(bb-w)
    return 1/(a-w)**2-1/(bb-w)**2
def pfg(fs,con):
    n=len(fs)
    if n==0: return 1.0
    if n%2: return 0.0
    s=0.0
    for j in range(1,n):
        g=con(fs[0],fs[j])
        if g==0: continue
        s+=(-1)**(j-1)*g*pfg(fs[1:j]+fs[j+1:],con)
    return s
def conxe(f,g):
    fx=f[0][0]=='X'; gx=g[0][0]=='X'
    if fx==gx: return 0
    return cxe(f,g) if fx else -cxe(g,f)
def conpsi(f,g):
    d=dot(f[1],g[1])
    return 0 if d==0 or f[2]==g[2] else d/(f[2]-g[2])
def wickX(ds,ks):
    if not ds: return 1.0
    v,z=ds[0]; s=0.0
    for k,w in ks:
        if z!=w:
            g=dot(v,k)
            if g!=0: s+=g/2/(z-w)
    if len(ds)==1: return s
    s*=wickX(ds[1:],ks)
    for j in range(1,len(ds)):
        g=dot(v,ds[j][0])
        if g!=0: s+= g/2/(z-ds[j][1])**2*wickX(ds[1:j]+ds[j+1:],ks)
    return s
def corr_term(fs):
    ncc=q=nx=0
    for f in fs:
        t=f[0]
        if t=='c': ncc+=f[1]
        elif t=='p': q+=f[1]
        elif t[0]=='X': nx+=1
        elif t[0]=='E': nx-=1
    if ncc!=3 or q!=-2 or nx!=0: return 0
    odd=[GR[f[0]] for f in fs if isodd(f)]
    inv=0
    for i in range(len(odd)):
        for j in range(i+1,len(odd)):
            if odd[i]>odd[j]: inv+=1
    r=float((-1)**inv)
    for t,sg in (('c',1),('p',-1)):
        l=[(f[1],f[2]) for f in fs if f[0]==t]
        for i in range(len(l)):
            for j in range(i+1,len(l)):
                e=sg*l[i][0]*l[j][0]
                r*=(l[i][1]-l[j][1])**e
    r*=pfg([f for f in fs if f[0][0] in 'XE'],conxe)
    if r==0: return 0
    r*=pfg([f for f in fs if f[0]=='s'],conpsi)
    if r==0: return 0
    ks=[(f[1],f[2]) for f in fs if f[0]=='k']; ds=[(f[1],f[2]) for f in fs if f[0]=='d']
    r*=wickX(ds,ks)
    for i in range(len(ks)):
        for j in range(i+1,len(ks)):
            g=dot(ks[i][0],ks[j][0])/2
            if g!=0: r*=abs(ks[i][1]-ks[j][1])**g
    return r
def corr(*ops): return sum(cf*corr_term(f) for cf,f in mul(*ops))
# building blocks
def U(eps,k,z): return mul(c(z),ep(-1,z),psi(eps,z),ek(k,z))
def U0(eps,k,z):
    return sc(-1,plus(mul(sc(R2,c(z)),dX(eps,z),ek(k,z)),mul(sc(R2/2,c(z)),psi(k,z),psi(eps,z),ek(k,z)),mul(eta(z),ep(1,z),psi(eps,z),ek(k,z))))
def closed(e1,e2,k,z,zb,pic=(0,0)):   # pic (1,1): both raised
    A=U0 if pic[0] else U; B=U0 if pic[1] else U
    return sc(-1,mul(A(e1,k,z),B(e2,scale(-1,k),zb)))
def dil(p,l,z,zb,pic=(0,0),s=None):
    out=[]
    for a in range(D): out+=closed(unit(a),unit(a),p,z,zb,pic)
    out+=sc(-1,closed(l,p,p,z,zb,pic))+sc(-1,closed(p,l,p,z,zb,pic))
    return sc(1/sqrt(8.0),out)
ZERO=[0.0]*D
def ph(nu,x): return U(nu,ZERO,x)
def ph0(nu,x): return U0(nu,ZERO,x)
def kap(x): return mul(cdc(x),ep(-2,x),dxi(x))
def zt(x): return mul(c(x),ep(-2,x),dxi(x))      # zeta^2 vertex
def k2(x): return mul(cdc(x),eta(x))             # kappa_2
random.seed(1)
def rv(): return [random.randint(-9,9)/7 for _ in range(D)]
def nullv():
    k=rv(); k[9]=1j*sqrt(dot(k[:9],k[:9])); return k
def transverse(k):
    v=rv(); a=dot(v,k); w=[0.0]*D; w[0]=1/k[0]; return add(v,scale(-a,w))
def lvec(p):
    pb=[x.conjugate() if isinstance(x,complex) else x for x in p]
    return scale(1/dot(p,pb),pb)
def qn(f):
    a=q=nx=0
    for x in f:
        t=x[0]
        if t=='c': a+=x[1]
        elif t=='p': q+=x[1]
        elif t[0]=='X': nx+=1
        elif t[0]=='E': nx-=1
    return a,q,nx
def ghostV(p_,z,zb,g1,g2):
    k=mul(ek(p_,z),ek(scale(-1,p_),zb))
    t1=mul(c(z),c(zb),ep(-2,z),dxi(z),eta(zb),k)
    t2=mul(c(z),c(zb),ep(-2,zb),dxi(zb),eta(z),k)
    return plus(sc(g1,t1),sc(g2,t2))
def mat(p_,z,zb,pic=(0,0)):
    return [t for a in range(D) for t in closed(unit(a),unit(a),p_,z,zb,pic)]
def dil2(p_,z,zb,g=(1.0,1.0)):
    return sc(8**-.5,plus(mat(p_,z,zb),ghostV(p_,z,zb,*g)))
def circ(z,r,n=8): return [(1.0/n,z+r*_ce(1j*pi*(2*j+1)/n)) for j in range(n)]
def sel(terms,want): return [t for t in terms if qn(t[1])==want]
def cT(terms): return sum(a*corr_term(f) for a,f in terms)
ce=lambda z: mul(c(z),eta(z))
S8=8**-.5
def dcirc(z0,zb0,r=.35,n=10):
    """average w.r.t. disc coordinate zeta=(z-z0)/(z-zb0), around z0"""
    out=[]
    for j in range(n):
        ze=r*_ce(1j*pi*(2*j+1)/n); out.append((1.0/n,(z0-ze*zb0)/(1-ze)))
    return out
def Xd(z0,zb0,r=.35,n=10): return [(w*a,f) for w,zz in dcirc(z0,zb0,r,n) for a,f in pco(zz)]
KZ=1.0
def UX(eps,kk,z,zb,r,n): return mul(Xd(z,zb,r,n),U(eps,kk,z))
def mat2(p_,z,zb,pic,r,n):
    lp=lvec(p_); mp_=scale(-1,p_)
    out=sc(8**.5,dil(p_,lp,z,zb,pic))
    A=(lambda e: UX(e,p_,z,zb,r,n) if e is lp else U0(e,p_,z)) if pic[0] else (lambda e:U(e,p_,z))
    B=(lambda e: UX(e,mp_,zb,z,r,n) if e is lp else U0(e,mp_,zb)) if pic[1] else (lambda e:U(e,mp_,zb))
    return out+sc(-1,mul(A(lp),B(p_)))+sc(-1,mul(A(p_),B(lp)))
def V2g(p_,z,zb,pic,g=S8,r=.35,n=10):
    """(ii), PCOs disc-averaged, using X zeta = KZ"""
    k=mul(ek(p_,z),ek(scale(-1,p_),zb))
    out=mat2(p_,z,zb,pic,r,n)
    if pic==(0,0): out+=mul(k,plus(sc(-1,mul(zt(z),ce(zb))),mul(ce(z),zt(zb))))
    if pic==(1,0): out+=mul(k,plus(sc(-KZ,ce(zb)),mul(Xd(z,zb,r,n),ce(z),zt(zb))))
    if pic==(0,1): out+=mul(k,plus(sc(-1,mul(zt(z),Xd(zb,z,r,n),ce(zb))),sc(KZ,ce(z))))
    if pic==(1,1): out+=mul(k,plus(sc(-KZ,mul(Xd(zb,z,r,n),ce(zb))),sc(KZ,mul(Xd(z,zb,r,n),ce(z)))))
    return sc(g,out)
def Bb(terms,be,nn=12,vec=None):
    s=0
    for zc,sg in ((-be,-1),(be,1)):
        g=vec or (lambda z:(1+z*z)/(1+be*be))
        r=.3*min(be,1)
        for w,zz in circ(zc,r,nn): s+=sg*w*(zz-zc)*g(zz)*cT(mul(b(zz),terms))
    return s

def xidiff(end, start):
    return [(a * b_, [('XD', q, r)]) for a, r in end for b_, q in start]


def symV(a, b_, k, z, zb, pic):
    return plus(closed(a, b_, k, z, zb, pic), closed(b_, a, k, z, zb, pic))


def close(a, b_, tol, name):
    err = np.abs(np.asarray(a) - np.asarray(b_)).max()
    assert err < tol, (name, a, b_)
    print('ok  %-62s err %.1e' % (name, err), flush=True)


def V1i(p_, pic): return dil(p_, lvec(p_), 1j, -1j, pic)
def V2n(p_, pic): return V2g(p_, 1j, -1j, pic, n=8)


def check_vertex_ii():
    random.seed(5); p = nullv(); nu = rv()
    V = plus(mat(p, 1j, -1j), ghostV(p, 1j, -1j, 1, 1))
    f = lambda y, W: cT(sel(mul(pco(y), W, ph(nu, .4)), (3, -2, 0))) / dot(p, nu)
    ys = (.3 + .7j, 1.1 - .3j, -.2 - 2j)
    close([f(y, V) for y in ys], [-2 * 8**.5] * 3, 1e-6, '(ii) closed for unit ghost terms; needs 1/sqrt8')
    m = [f(y, mat(p, 1j, -1j)) for y in ys]
    assert abs(m[0] - m[1]) > .1; print('ok  (ii) without its ghost terms is not closed')
    close([f(y, V1i(p, (0, 0))) for y in ys], [-2] * 3, 1e-6, '(i) one-point function -2 k.nu')
    for pic, s in (((1, 0), -1), ((0, 1), 1)):
        for Vf in (V1i, V2n):
            close(cT(sel(mul(Vf(p, pic), kap(.7)), (3, -2, 0))), s * 8**.5, 1e-4, 'disc kappa one-point, PCO %s' % (pic,))


def check_kappa_loop():
    random.seed(5); p = nullv()
    for be in (.5, 1., 2.):
        u = 2 * np.arctan(be); ct = 1 / np.tan(u)**2; cs = 1 / np.sin(u)**2
        for Vf, want in ((V1i, ct), (V2n, ct + .5 * cs)):
            val = Bb(sel(mul(Vf(p, (1, 1)), kap(-be), kap(be)), (4, -2, 0)), be) / (-2j * 2**.5)
            close(val * (1 + be**2) / 4, want, 1e-3, 'kappa loop density %s beta=%s' % (Vf.__name__, be))


def check_xmap():
    random.seed(11); y = 1e-7
    while True:
        k = nullv()
        if abs(k[0]) > .3: break
    c_, d = transverse(k), transverse(k); p = nullv()
    P, K, L = (np.array(v, complex) for v in (p, k, lvec(p)))
    ekm = np.outer(c_, d) + np.outer(d, c_); tk = np.trace(ekm)
    e8k = K - L * (P @ K) - P * (L @ K)
    V2 = symV(c_, d, k, 1j * y, -1j * y, (1, 0))
    for Vf, nm in ((V1i, 'i'), (V2n, 'ii')):
        V1 = Vf(p, (1, 0))
        for wall, xs in ((1, (.5, -1.)), (2, (.5, -1.))):
            for X in xs:
                x = X * y if wall == 1 else X
                X0 = xid(-1j * y, x) if wall == 1 else [(w, [('XD', x, zz)]) for w, zz in dcirc(-1j, 1j, .35, 8)]
                got = np.array([-sum(a0 * corr_term(f) for a0, f in mul(X0, V1, V2, ep(-1, x), psi(unit(a), x))) for a in range(10)])
                h = 1 / (1 + X * X)
                if wall == 1:
                    got = got * y
                    want = tk * (-1j * P - 2j * h * K - 2 * X * h * K) + 4j * h * (ekm @ P)
                else:
                    want = tk * P * (-2j + 2 / X) * h
                    want = want + (tk * (-1j / X**2 * K + .5j * h * e8k) if nm == 'i' else tk * K * (-1.5j / X**2 + 1j * h))
                close(got / np.abs(want).max(), want / np.abs(want).max(), 2e-4, 'x-map wall %d, vertex (%s), X=%s' % (wall, nm, X))


def OA(p, z, zb, n=10, r=.3):
    """X Xt Lambda, with V(ii) - V(i) = Q Lambda."""
    l = lvec(p); mp_ = scale(-1, p)
    return sc(.5, plus(mul(Xd(z, zb, r, n), U(l, p, z), ek(mp_, zb)), mul(Xd(zb, z, r, n), U(l, mp_, zb), ek(p, z))))


PO = _ce(1j * pi / 3)


def cyc(s_, be, du):
    i, j, k = s_, (s_ + 1) % 3, (s_ + 2) % 3
    z = [0] * 3; z[i] = -be; z[j] = be - (1 + be**2) * du; z[k] = be + (1 + be**2) * du
    return z, [{'z': zt, 'k': k2}['zkz'[m]](z[m]) for m in range(3)], be + ((PO - 2) / PO) * (1 + be**2) * du


def Bedge(T, be, nb):
    val = 0
    for zc, sg in ((-be, -1), (be, 1)):
        for w, zz in circ(zc, .45 * min(be, 1), nb):
            val += sg * w * (zz - zc) * (1 + zz * zz) / (1 + be * be) * cT(mul(b(zz), T))
    return val


def check_Y():
    random.seed(11); p = nullv(); du = 1e-3
    for be in (1., 2.):                         # vertex (i), direct wall, one of the three cyclic terms
        z, ops, P = cyc(0, be, du)
        rad = [.2 * min(abs(z[m] - z[q]) for q in range(3) if q != m) for m in range(3)]
        c1, c3 = circ(z[0], rad[0], 6), circ(z[2], rad[2], 6)
        pcs = [(w * a, f) for w, zz in c3 for a, f in pco(zz)]
        T = sel(mul(xidiff([(1., -1j)], c1), pcs, V1i(p, (1, 0)), *ops), (4, -2, 0))
        T += sel(mul(xidiff([(1., P)], c3), V1i(p, (1, 1)), *ops), (4, -2, 0))
        close(Bedge(T, be, 12) * 1j / 2**.5 * be**2 / (1 + be**2), .5, 6e-3, 'Y wall, vertex (i), beta=%s' % be)
    for be in (.5, 1.):                        # (ii)-(i), edge form
        tot = 0
        for s_ in range(3):
            z, ops, P = cyc(s_, be, du)
            tot += Bedge(sel(mul(OA(p, 1j, -1j), pco(P), *ops), (4, -2, 0)), be, 12)
        got = tot * 1j / 2**.5 * (1 + be**2) / 2; u = 2 * np.arctan(be)
        close(got, .5 / np.sin(u)**2 - 1, 1e-2, 'Y difference density (ii)-(i), beta=%s' % be)


def check_edge_full():
    random.seed(11); p = nullv(); R = 1e6
    for u in (.5, 2.2):
        z, zb = _ce(1j * u), _ce(-1j * u); O = OA(p, z, zb, 10); sv = su = n = 0
        vv = lambda Z: (Z * Z - 1) / (z - zb).imag
        for a in range(10):
            f0 = mul(cdc(0.), ep(-1, 0.), psi(unit(a), 0.)); f1 = ph(unit(a), R); T = sel(mul(O, f0, f1), (4, -2, 0))
            sv += sum(w * zz * zz * cT(mul(b(zz), T)) for w, zz in circ(0., .05, 8))
            su += sum(w * zz * vv(zz) * cT(mul(b(zz), T)) for w, zz in circ(0., .05, 8))
            su += sum(w * (zz - R) * vv(zz) * cT(mul(b(zz), T)) for w, zz in circ(R, .3 * R, 16))
            n += cT(mul(f0, f1))
        close([sv / n * np.tan(u), su / n], [1j / 2**.5, 0], 1e-3, 'strip edge form on phi: cot(u) dlnv, no du, u=%s' % u)


def integral(f, L):
    """int f du over (1/L, pi-1/L); f is affine in q = cot^2 u."""
    a = f(0.); k = f(1.) - a
    return a * (pi - 2 / L) + k * (2 / np.tan(1 / L) - pi + 2 / L)


def split(f):
    a, b_ = (integral(f, L) for L in (1e4, 2e4)); s = (b_ - a) / 1e4; return s, a - 1e4 * s


def totals():
    """[analytic] combine densities (functions of q = cot^2 u) into Lambda and constant parts."""
    cot2 = lambda q: q; csc2 = lambda q: 1 + q
    # x map: dx/x^2 over |x|>1/Lambda gives 2 Lambda, dx/(1+x^2) gives pi; coefficient of k times its trace
    tab = {'X': {'i': (-2 * 1.0 * 10, .5 * 8), 'ii': (-2 * 1.5 * 10, 1. * 10)}}
    ent = {v: {'X': (tab['X'][v][0], tab['X'][v][1] * pi)} for v in ('i', 'ii')}
    ent['i'].update(Y=split(csc2), kappa=split(cot2), Rwall=split(lambda q: 8 * q))
    ent['ii'].update(Y=split(lambda q: csc2(q) + .5 * csc2(q) - 1), kappa=split(lambda q: cot2(q) + .5 * csc2(q)), Rwall=split(lambda q: 12 * q))
    # massless supertrace of the strip edge: ten phi (-cot^2/2), kappa (csc^2/2), Y (csc^2/2-1); R wall change is minus that
    q = np.array([0., .3, 2.]); ns = -5 * q + .5 * (1 + q) + .5 * (1 + q) - 1
    close(ns, -4 * q, 1e-12, '[analytic] NS edge supertrace = -4 cot^2 (8 net states)')
    out = {}
    for v in ('i', 'ii'):
        L = sum(e[0] for e in ent[v].values()); C = sum(e[1] for e in ent[v].values()); out[v] = C
        print('   vertex (%s):' % v, {n: (round(e[0], 2), '%.3f pi' % (e[1] / pi)) for n, e in ent[v].items()}, 'TOTAL', round(L, 3), '%.3f pi' % (C / pi))
        assert abs(L) < .01 and abs(C - {'i': -5, 'ii': -4}[v] * pi) < .05
    assert abs(out['ii'] - out['i'] - 2 / (2 / pi)) < .05
    print('ok  [analytic] Lambda cancels; totals -5 pi, -4 pi; difference +pi = 2/|A|')
    close(-1 - 1 - 8 + 10, 0, 1e-12, '[analytic] response to a change of the disc local radius')


if __name__ == '__main__':
    t0 = time.time()
    check_vertex_ii(); check_kappa_loop(); check_xmap(); check_edge_full(); check_Y(); totals()
    print('all checks passed in %.0f s' % (time.time() - t0))
