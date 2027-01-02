"""D431 lane E: charge-two weight. Every number quoted in CHARGE-TWO.md. Run time well under 2 min.
Own code throughout; nothing is imported from the G49 folders."""
from fractions import Fraction as F
from math import factorial, comb
import itertools, random
import numpy as np, sympy as sp, mpmath as mp

random.seed(7); np.random.seed(7)
sig = lambda k: sum(F(1, d) for d in range(1, k+1) if k % d == 0)
def mul(a, b, N): return [sum(a[i]*b[n-i] for i in range(n+1)) for n in range(N+1)]
def serexp(c, N):                       # exp of a series with c[0]=0
    e = [F(1)]+[F(0)]*N
    for n in range(1, N+1): e[n] = sum(j*c[j]*e[n-j] for j in range(1, n+1))/F(n)
    return e
def serlog(z, N):
    c = [F(0)]*(N+1)
    for n in range(1, N+1): c[n] = z[n]-sum(j*c[j]*z[n-j] for j in range(1, n))/F(n)
    return c
def eta_inv(chi, N): return serexp([F(0)]+[chi*sig(k) for k in range(1, N+1)], N)
part = [int(a) for a in eta_inv(1, 8)]
assert part == [1, 1, 2, 3, 5, 7, 11, 15, 22]

# ---------- 1. Hilbert schemes of a compact surface ----------
chi = sp.symbols('chi')
h2 = sp.expand(chi*(chi-1)/2 + 2*chi)   # two distinct points + P^1 over the diagonal
assert sp.expand(h2-(chi**2/2+sp.Rational(3, 2)*chi)) == 0
for c in (24, 6, 3): assert eta_inv(c, 2)[2] == F(c*c, 2)+F(3, 2)*c

# ---------- 2. Omega background: contour integral, fixed points, closed form ----------
def nek(k, e):
    """Young-diagram sum, tangent weights e1,e2, normal e3,e4, sum zero; centre INCLUDED."""
    e1, e2, e3, e4 = e; tot = F(0)
    def parts(n, m):
        if n == 0: yield []; return
        for a in range(min(n, m), 0, -1):
            for r in parts(n-a, a): yield [a]+r
    for Y in parts(k, k):
        YT = [sum(1 for a in Y if a > j) for j in range(Y[0])]; w = F(1)
        for i, a in enumerate(Y):
            for j in range(a):
                arm, leg = a-j-1, YT[j]-i-1
                E = -leg*e1+(arm+1)*e2
                for z in (E, e1+e2-E): w *= (z+e3)/z
        tot += w
    return tot
def jk(k, e):
    """(1/k!) iterated residues of SWY (C.24), centre restored. Charge +1 poles in every variable
    (v=(1,..,1)). Poles are split by an offset with sum(e)=delta, removed by high precision."""
    mp.mp.dps = 160; d = mp.mpf(10)**-40
    ev = [mp.mpf(x.numerator)/x.denominator for x in e]
    s3 = [ev[0]+ev[1], ev[0]+ev[2], -(ev[1]+ev[2])]; dl = [ev[a]+d*r for a, r in enumerate((3, 5, 7, 11))]
    pref = (s3[0]*s3[1]*s3[2]/(ev[0]*ev[1]*ev[2]*ev[3]))**k
    # linear forms: (coefficients, constant, formal height).  height>0 <=> 'upper' pole side
    num, den = [], []
    u = lambda i, s=1: tuple(s if a == i else 0 for a in range(k))
    for i in range(k):
        num += [(u(i), ev[2], 0), (u(i), ev[3], 0)]
        den += [(u(i), d*13*(i+1), -1), (u(i), -(ev[0]+ev[1])+d*17, +1)]   # t=0 in, t=eps out
        for j in range(k):
            if i != j:
                v = tuple(a-b for a, b in zip(u(i), u(j)))
                num += [(v, 0, 0)]+[(v, s, 0) for s in s3]
                den += [(v, dl[a], -1e-2*(1+.1*a)) for a in range(4)]
    def sub(f, n, pole):                # t_n -> pole(t_{>n})
        c, c0, h = f; a = c[n]
        return (tuple(0 if q == n else c[q]+a*pole[0][q] for q in range(k)), c0+a*pole[1], h+a*pole[2])
    def rec(n, N, D):
        if n == k:
            p = mp.mpf(1)
            for f in N: p *= f[1]
            for f in D: p /= f[1]
            return p
        tot = mp.mpf(0)
        for q, f in enumerate(D):
            a = f[0][n]
            if a == 0: continue
            pole = (tuple(0 if r == n else -mp.mpf(f[0][r])/a for r in range(k)), -f[1]/a, -f[2]/a)
            # a pole is taken when it lies on the charge +1 side (t_i=0 in, t_i=t_j-E in, t_i=eps out)
            if not is_in(pole[2]): continue
            tot += rec(n+1, [sub(g, n, pole) for g in N], [sub(g, n, pole) for r, g in enumerate(D) if r != q])/a
        return tot
    is_in = lambda h: h > 0
    return pref*rec(0, num, den)/factorial(k)
def rand_e():
    while True:
        a = [F(random.randint(-30, 30), random.randint(1, 9)) for _ in range(3)]
        e = a+[-sum(a)]
        if all(i*e[0]+j*e[1] != 0 for i in range(-7, 8) for j in range(-7, 8) if (i, j) != (0, 0)) and e[2] and e[3]: return e
for _ in range(3):
    e = rand_e(); x = (e[0]+e[2])*(e[1]+e[2])/(e[0]*e[1])
    closed = serexp([F(0)]+[x*sig(k) for k in range(1, 7)], 6)
    for k in range(1, 7): assert nek(k, e) == closed[k]
print('fixed-point sums = exp(x sum sigma_{-1} q^k), x=(e1+e3)(e2+e3)/(e1e2), k<=6: exact')

for _ in range(2):
    e = rand_e(); x = (e[0]+e[2])*(e[1]+e[2])/(e[0]*e[1])
    for k in (1, 2, 3):
        v, w = jk(k, e), nek(k, e); assert abs(v-mp.mpf(w.numerator)/w.denominator) < mp.mpf(10)**-30*(1+abs(v))
print('JK residues of SWY (C.24) = fixed-point sums, k=1,2,3')
# centred integral (one factor x removed) is NOT a function of the limit e->0: it depends on x
X = sp.symbols('x')
def centred(k):
    c = [0]+[X*sp.Rational(sig(j).numerator, sig(j).denominator) for j in range(1, k+1)]; z = [sp.Integer(1)]
    for n in range(1, k+1): z.append(sp.expand(sum(j*c[j]*z[n-j] for j in range(1, n+1))/n))
    return sp.expand(z[k]/X)
assert centred(2) == sp.Rational(3, 2)+X/2
for k in range(1, 8):
    c = centred(k); assert c.subs(X, 1) == part[k] and c.subs(X, 0) == sp.Rational(sig(k).numerator, sig(k).denominator)
# SWY: m->0 at fixed e1,e2 gives x=1.  Other paths to the same undeformed point give any x.
e1, e2, m, s = sp.symbols('e1 e2 m s'); xx = (e1-m)*(e2-m)/(e1*e2)
assert sp.limit(xx, m, 0) == 1 and sp.simplify(xx.subs(m, e1)) == 0
assert sp.simplify(xx.subs({e1: s, e2: s, m: 3*s})) == 4
# numerator = equivariant c2(T)-c2(N), with e3=-m, e4=m-e1-e2
assert sp.expand((e1-m)*(e2-m)-(e1*e2-(-m)*(m-e1-e2))) == 0
print('centred k=2 integral = 3/2 + x/2; SWY limit x=1 gives 2, exact centre modes x=0 give 3/2')

# ---------- 3. compact toric surfaces: gluing local pieces gives exp(number * sum) ----------
def toric(a):                           # N = O(-a)+O(a-3) on P^2, so c1(N)=-c1(T)
    l = [F(0), F(101), F(1009, 7)]; out = []
    for i in range(3):
        j, k = [q for q in range(3) if q != i]
        t = (l[j]-l[i], l[k]-l[i]); n3 = a*l[i]+F(2, 7)
        out.append((t[0], t[1], n3, -t[0]-t[1]-n3))
    return out
for a in range(-2, 6):                  # N=O(-a)+O(a-3) on P^2: c2(T)-c2(N)=3-a(3-a)
    pts = toric(a); N = 4; Z = [F(1)]+[F(0)]*N
    for e in pts: Z = mul(Z, [F(1)]+[nek(k, e) for k in range(1, N+1)], N)
    L = serlog(Z, N); w = 3-a*(3-a)
    assert all(L[k] == w*sig(k) for k in range(1, N+1)), (a, L, w)
    assert Z[2] == F(w*w, 2)+F(3, 2)*w and Z[2].denominator == 1
# integrality: w0^2/2 + wt*w0 is an integer for odd w0 (a=1: w0=1; a=0: w0=3) only if wt is half-integral
assert [(F(9, 2)+3*wt).denominator for wt in (F(1), F(3, 2), F(2))] == [2, 1, 2]
print('P^2 with split normal bundle: log Z = int(c2T-c2N) sum sigma_{-1}(k) q^k, integers, a=-2..5')

# ---------- 4. SWY (4.4),(4.5),(4.8) measure: separated pair = product of charge-one measures / 2! ----------
P = [np.array([[0, 1], [1, 0]], complex), np.array([[0, -1j], [1j, 0]]), np.array([[1, 0], [0, -1]], complex)]
def kron(*a):
    r = np.eye(1)
    for b in a: r = np.kron(r, b)
    return r
G = []
for j in range(5):
    for p in (P[0], P[1]): G.append(kron(*([P[2]]*j+[p]+[np.eye(2)]*(4-j))))
chir = np.real(np.diag(kron(*[P[2]]*5))); R_, L_ = np.where(chir > 0)[0], np.where(chir < 0)[0]
r = np.random.randn(10); rn = np.linalg.norm(r)
assert abs(abs(np.linalg.det(sum(r[a]*G[a] for a in range(10))[np.ix_(L_, R_)]))/rn**16-1) < 1e-9
C = sp.symbols('C', positive=True); pi = sp.pi
logs = lambda k, V: sp.Integer(2)**(-12*k*k)*pi**(-sp.Rational(9*k*k, 2))*C**(-sp.Rational(7*k*k, 2))/(4**(k*k)*V)
VU1, VU2 = 2*pi, sp.symbols('V2', positive=True)
boson = (16*pi/C)**9                    # nine transverse complex modes, action C r^2|Y|^2/8, r^-18 removed
ferm = (C/sp.sqrt(2))**16              # |det(C r.Gamma/sqrt2)|, r^16 removed
orbit = VU2/(2*VU1**2)                  # U(2)/(U(1)^2 x S_2), r^2 removed; -18+16+2=0
assert sp.simplify(logs(2, VU2)*boson*ferm*orbit/logs(1, VU1)**2) == sp.Rational(1, 2)
# trace-orthonormal centre 1_k/sqrt k: x -> k^2, eight theta -> k^-4, gauge circle -> k^-1/2
assert 2-4-sp.Rational(1, 2) == -sp.Rational(5, 2)
print('separated pair weight from (4.4): exactly 1/2!; centre power k^(-5/2), (4.14) prints k^(-7/2)')

# ---------- 5. fall-off: Pfaffian with the eight common theta removed ----------
eta = np.zeros((3, 4, 4))
for c, (i, j, k) in enumerate([(0, 1, 2), (1, 2, 0), (2, 0, 1)]):
    eta[c, j, k] = 1; eta[c, k, j] = -1; eta[c, i, 3] = 1; eta[c, 3, i] = -1
etab = eta.copy(); etab[:, :, 3] *= -1; etab[:, 3, :] *= -1
S6 = [eta[c] for c in range(3)]+[1j*etab[c] for c in range(3)]
S6b = [eta[c] for c in range(3)]+[-1j*etab[c] for c in range(3)]
s4 = [1j*p for p in P]+[np.eye(2)]; eps = np.array([[0, 1], [-1, 0]])
T = [np.diag([1, 1])/2**.5, np.diag([1, -1])/2**.5, P[0]/2**.5, P[1]/2**.5]
def fermion_matrix(a, ch, w):
    """adjoint theta(4 gen,2,4), lambda(4,2,4), mu(2,4), mubar(2,4). Coefficients of unit size."""
    n = 80; M = np.zeros((n, n), complex)
    th = lambda g, al, A: 8*g+4*al+A; la = lambda g, al, A: 32+8*g+4*al+A
    mu = lambda i, A: 64+4*i+A; mb = lambda i, A: 72+4*i+A
    def add(p, q, v): M[p, q] += v; M[q, p] -= v
    for g in range(4):
        for h in range(4):
            com = lambda Z: np.trace(T[g]@(Z@T[h]-T[h]@Z))
            cx, cc = [com(z) for z in a], [com(z) for z in ch]
            for A in range(4):
                for al in range(2):
                    for be in range(2):
                        add(th(g, al, A), la(h, be, A), sum(cx[q]*(eps@s4[q])[al, be] for q in range(4)))
                        for B in range(4):
                            add(th(g, al, A), th(h, be, B), .5*eps[al, be]*sum(cc[q]*S6[q][A, B] for q in range(6)))
                            add(la(g, al, A), la(h, be, B), .5*eps[al, be]*sum(cc[q]*S6b[q][A, B] for q in range(6)))
    for i in range(2):
        for A in range(4):
            for j in range(2):
                for B in range(4): add(mb(i, A), mu(j, B), sum(ch[q][i, j]*S6[q][A, B] for q in range(6)))
                for g in range(4):
                    for al in range(2):
                        add(mb(i, A), la(g, al, A), T[g][i, j]*w[j, al])
                        add(mu(j, A), la(g, al, A), T[g][i, j]*(w[i].conj()@eps)[al])
    return M
herm = lambda z: z+z.conj().T
ya = [herm(np.triu(np.random.randn(2, 2)+1j*np.random.randn(2, 2), 1)) for _ in range(4)]
yc = [herm(np.triu(np.random.randn(2, 2)+1j*np.random.randn(2, 2), 1)) for _ in range(6)]
dc = [np.diag(np.random.randn(2)) for _ in range(6)]; w = np.random.randn(2, 2)+1j*np.random.randn(2, 2)
uh = np.random.randn(4); uh /= np.linalg.norm(uh)
def logpf(R, drop):
    a = [np.diag([R*uh[q]/2, -R*uh[q]/2])+ya[q]/R for q in range(4)]; c = [dc[q]+yc[q]/R for q in range(6)]
    keep = [i for i in range(80) if i not in drop]
    return .5*np.linalg.slogdet(fermion_matrix(a, c, w)[np.ix_(keep, keep)])[1]
com8, rel8 = list(range(8)), list(range(8, 16)); sl = {}
for name, drop in (('common 8 from the waves', com8), ('all 16 from the waves', com8+rel8)):
    sl[name] = (logpf(400., drop)-logpf(100., drop))/np.log(4)-16      # 16 removed by orbit and bosons
    print('   power of r,', name, round(sl[name], 3))
assert abs(sl['common 8 from the waves']+12) < .05 and abs(sl['all 16 from the waves']) < .05

# lift j of the 4 pairs of relative modes at size e: e^j r^(-8+3j), cut off at r ~ 1/e -> e^(8-2j)
assert [8-2*j for j in range(5)] == [8, 6, 4, 2, 0]
# k-power of the four-photon ratio: centre -5/2, sqrt(k) in Z_k, k^2 from four traces
assert -sp.Rational(5, 2)+sp.Rational(1, 2)+2 == 0

# ---------- 6. geometric core, with split-wave phases ----------
rr, t, ph, ps = sp.symbols('r theta phi psi', positive=True); V = 1-rr**-4
q = [rr, t, ph, ps]; g = sp.zeros(4); g[0, 0] = 1/V; g[1, 1] = rr**2/4
s3v = sp.Matrix([0, 0, sp.cos(t), 1]); g += rr**2/4*V*s3v*s3v.T; g[2, 2] += rr**2/4*sp.sin(t)**2
gi = g.inv().applyfunc(sp.simplify)
Gam = [[[sp.simplify(sum(gi[i, l]*(sp.diff(g[l, j], q[k])+sp.diff(g[l, k], q[j])-sp.diff(g[j, k], q[l])) for l in range(4))/2)
         for k in range(4)] for j in range(4)] for i in range(4)]
pt = {t: sp.Rational(7, 10), ph: 0, ps: 0}; rv = sp.Rational(13, 10)
def Rie(i, j, k, l):
    return sp.diff(Gam[i][j][l], q[k])-sp.diff(Gam[i][j][k], q[l])+sum(Gam[i][k][n]*Gam[n][j][l]-Gam[i][l][n]*Gam[n][j][k] for n in range(4))
for rv in (1.3, 2.1):
    sb = {rr: rv, t: .7}
    Rn = np.array([[[[float(sp.sympify(Rie(i, j, k, l)).subs(sb)) for l in range(4)] for k in range(4)] for j in range(4)] for i in range(4)])
    gn = np.array(g.subs(sb), float); gin = np.linalg.inv(gn)
    Kr = np.einsum('ijkl,abcd,ia,jb,kc,ld->', Rn, Rn, gn, gin, gin, gin); assert abs(Kr*rv**12/384-1) < 1e-8
# chi density |Riem|^2/(32 pi^2), volume pi^2 r^3 dr on S^3/Z_2  ->  12 r^-9 dr
assert sp.integrate(12*rr**-9, (rr, 1, sp.oo)) == sp.Rational(3, 2)
mp.mp.dps = 20
wave = lambda p: mp.quad(lambda z: 12*z**-9*2*mp.besselj(1, p*z)/(p*z), [1, 2, 4, 8, 20, 60])
assert abs(wave(.01)-1.5) < 1e-4 and abs((1.5-wave(.02))/.02**2-.25) < 1e-3   # slope = <r^2>/8 = 2/8
print('Eguchi-Hanson: 12 r^-9 dr -> 3/2; a phase exp(iP.r) changes it by -P^2/4+..., no finite jump')

# ---------- 7. the D425 mixed shift: which lift of the exact modes is local? ----------
shift = lambda rho, ph: F(1, 4)*((1+rho)**4-(2*rho)**4)*(1+ph)
assert shift(0, 1) == F(1, 2) and shift(1, 1) == shift(1, 0) == 0
# mass form of theta_1,theta_2 is (1/2)[[1+rho,rho-1],[rho-1,1+rho]]; cross term absent only at rho=1
rho = sp.symbols('rho'); U = sp.Matrix([[1, 1], [1, -1]])/sp.sqrt(2)
K = sp.simplify(U*sp.diag(rho, 1)*U.T); assert sp.solve(K[0, 1], rho) == [1]

# ---------- 8. exact compact counts ----------
N = 8; th = {}                           # -theta_1^2/eta^6 = (y-2+1/y) prod (1-yq)^2(1-q/y)^2/(1-q)^2... expanded
ser = {(0, 1): 1, (0, 0): -2, (0, -1): 1}
def times(ser, d, e, sgn):               # multiply by (1+sgn y^e q^d)
    o = dict(ser)
    for (n, l), v in ser.items():
        if n+d <= N: o[(n+d, l+e)] = o.get((n+d, l+e), 0)+sgn*v
    return o
for n in range(1, N+1):
    for e in (1, 1, -1, -1): ser = times(ser, n, e, -1)
    for _ in range(4):                   # eta^2*... : (1-q^n)^{2-6} = 1/(1-q^n)^4
        o = {}
        for (a, l) in sorted(ser): o[(a, l)] = ser[(a, l)]
        for a in range(N+1):
            for (b, l) in [kk for kk in list(o) if kk[0] == a]:
                if a+n <= N: o[(a+n, l)] = o.get((a+n, l), 0)+o[(b, l)]
        ser = o
c = {}
for (n, l), v in ser.items():
    if v: assert c.setdefault(4*n-l*l, v) == v
assert [c[D] for D in (-1, 0, 3, 4, 7, 8)] == [1, -2, 8, -12, 39, -56]
# lattice: a.b.D on H^2(T^6), principal polarisation: det +-2, signature (7,8); S has b2=16, signature (7,9)
B = list(itertools.combinations(range(6), 2))
def sgn(p):
    return 0 if len(set(p)) < 6 else (-1)**sum(p[i] > p[j] for i in range(6) for j in range(i+1, 6))
Q = np.array([[sum(sgn(a+b+d) for d in ((0, 1), (2, 3), (4, 5))) for b in B] for a in B])
ev = np.linalg.eigvalsh(Q); assert round(abs(np.linalg.det(Q))) == 2 and (ev > 0).sum() == 7 and (ev < 0).sum() == 8
# so the one extra class has square -2, gives fluxes q^(n^2); the rest must be Euler numbers of Hilb^n(S)
h = eta_inv(6, 4); flux = [1, 2, 0, 0, 2]
assert [int(a) for a in mul(h, flux, 4)[:3]] == [c[-1], c[3], c[7]] == [1, 8, 39]
assert int(mul(h, flux, 4)[3]) == c[11] == 152
for wt, tot, full in ((1, 24, 36), (F(3, 2), 27, 39), (2, 30, 42)):
    assert 18+6*wt == tot and tot+2*6 == full
assert [288+24*F(j, 2) for j in (2, 3, 4)] == [312, 324, 336] and [int(a) for a in eta_inv(24, 3)] == [1, 24, 324, 3200]
w2 = (c[7]-2*6-F(36, 2))/6; w3 = (c[11]-2*27-F(216, 6)-36*w2)/6
assert w2 == F(3, 2) and w3 == F(4, 3)
print('T^6 index: c(7)=39 -> 27 -> weight', w2, '; c(11)=152 -> weight', w3, '; K3: 324 -> 3/2')
print('ALL PASSED')
