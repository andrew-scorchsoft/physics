#!/usr/bin/env python3
"""Checks for PURE-D1-MEASURE.md: one D(-1) in flat space, order phi^2, long stubs.

    W (annulus, retained massless strips removed) = 12 kappa - 16 l - g + z/2        (*)
kappa, l : maps phi -> x, psi -> theta;  g : SFT gauge parameter -> rigid U(1) parameter;  z : slope of the auxiliary xi^1 kinetic term.

Section: V4 = four NS legs at 0,t,1,infinity.  Size of leg 4's local coordinate q(t) e^a, its centre c(t); legs 1-3 by cyclic symmetry.
Changer weights p_ij(t) = weight of 'legs i,j in picture 0', cyclic and reflection symmetric.  Every correlator is free-field and computed here;
nothing is fixed by asking (*) to hold.  Signs of two-changer terms come from the b c OPE.  One process, about a minute.
"""
import itertools, sympy as sp, mpmath as mp
import numpy as np
R = sp.Rational
a1, a2, w, s, y, c4, c1, eps = sp.symbols('a1 a2 w s y c4 c1 epsilon')   # exp of strip positions; w: changer on leg 4 side, s: on the other leg
fz = lambda e: sp.factor(sp.cancel(sp.together(e)))
def avg_out(x, P, c):                                  # X_0 = contour of X about the centre c of a leg at infinity: polynomial part at P=c
    n, d = sp.fraction(sp.cancel(sp.together(x))); q, _ = sp.div(sp.Poly(n, P), sp.Poly(d, P)); return sp.factor(q.as_expr().subs(P, c))
def avg_in(x, P, c): v = sp.Symbol('v_'); return avg_out(x.subs(P, 1/v), v, c)

# ------------------------------------------------ 1. annulus: torus correlators, NS minus R, massless coefficient of the GSO trace
th = lambda Z, r=1: 1+r*eps*(Z+1/Z)                    # theta_3 (r=1), theta_4 (r=-1), eps=q^(1/2); common q^(-1/2) from eta^-12 taken out
o1 = lambda x: sp.cancel(sp.together(sp.diff(x, eps).subs(eps, 0)))      # GSO: odd in eps
def first(k, j, P):                                    # (xi_j - xi_P) eta e^phi psi(k) c e^-phi psi(j): dT component
    return o1((1+2*eps)**3*th(k/j)*th(P/k)/th(P/j)*(P-j)*k/((P-k)*(k-j)))
def second(a, b, P, bc):                               # (xi_a - xi_b) X(P), both phi in picture -1 (X gives d eta b e^2phi + d(eta b e^2phi))
    E2 = lambda p, q: (p-q)**2/(p*q); k, j = a1, a2
    N = th(a*b*P**2/(y**2*k*j))/(th(b*P**2/(y*k*j))*th(a*P**2/(y*k*j)))
    x = o1((1+2*eps)**4*th(k/j)*N*(a-b)*y/((a-y)*(b-y))*k*j/(k-j)**2*E2(k, P)*E2(j, P))
    return fz(sp.cancel(sp.diff(x, y)*y).subs(y, P)*bc(P)+P*sp.diff(sp.cancel(x.subs(y, P))*bc(P), P))
S = lambda Z: R(1, 2)*(Z+1)/(Z-1); bcT = lambda P: S(a1/P)-S(a2/P); one = lambda P: sp.Integer(1)
gT = {'00': 0, '1A': -avg_out(first(a1, a2, w), w, c4), '2A': avg_out(first(a2, a1, w), w, c4),
      '1B': -avg_in(first(a1, a2, s), s, c1), '2B': avg_in(first(a2, a1, s), s, c1)}
both = lambda a, b, P, bc: avg_in(avg_out(second(a, b, P, bc), w, c4), s, c1)
gT['AB'] = fz(gT['1A']+both(a1, s, w, bcT)); gx = {k: 0 for k in gT}; gx['AB'] = fz(-both(a1, s, w, one))   # dx: sign from <b_T c c b> versus <c b>
assert fz(gT['AB']-gT['1B']-both(a1, w, s, bcT)) == 0                                # other order of the two moves
for g_, P, av, c in (('A', w, avg_out, c4), ('B', s, avg_in, c1)):                  # normalisation and sign of the two-changer term
    assert fz(av(second(a1, a2, P, bcT), P, c)-(gT['2'+g_]-gT['1'+g_])) == 0
X_ = lambda e: a1*sp.diff(e, a1)                       # d/dx at c=0: one changer on the NS strip kills the whole massless trace, as X_0 does in R
for k in ('1A', '2A', '1B', '2B'): assert fz(X_(sp.sympify(gT[k]).subs({c4: 0, c1: 0}))-8*a1*a2/(a1-a2)**2) == 0
print('1  annulus: walls', {k: v for k, v in gT.items()})

# ------------------------------------------------ 2. xi^1 xi^1 phi phi disc: 1-form on V4, xi^1 = c dc dxi e^-2phi at 0 and infinity
def form(kept, Xs, var):
    """coefficient of (dz1, dz2, dlog r_0, dlog r_inf)[var]; l -> infinity taken by hand"""
    zs = (a1, a2); coef = 1; par = []; fin = []; ch = []
    for n in range(2):
        ch.append((1 if kept[n] else -1, zs[n]))
        if kept[n]:
            if var == n: return sp.Integer(0)
            par.append('e')
        elif var == n: coef *= (-1)**n
        else: par.append('c'); fin.append(zs[n])
    t0, t8 = var != 2, var != 3; coef *= -1 if var == 2 else 1
    par += ['c']*(2 if t0 else 1)+['x']+['c']*(2 if t8 else 1)+['x']+['e', 'b']*len(Xs); sg = 1
    for i, u in enumerate(par):
        if u in 'xe': sg *= (-1)**sum(v in 'bc' for v in par[:i])
    gh = [u for u in par if u in 'xe']; bc = [u for u in par if u in 'bc']
    for i, u in enumerate(gh): sg *= (-1)**gh[:i].count('e') if u == 'x' else 1
    for i, u in enumerate(bc): sg *= (-1)**bc[:i].count('c') if u == 'b' else 1
    x = fin+[sp.Integer(0)]; G = sp.Integer(1)
    for p, q in itertools.combinations(x, 2): G *= p-q
    if t0: G *= -sp.prod(fin)
    nc, no = len(fin)+(2 if t0 else 1), 2 if t8 else 1
    if nc+no-len(Xs) != 3: return sp.Integer(0)
    for p, q in itertools.combinations(Xs, 2): G *= p-q
    for P in Xs: G /= sp.prod([P-p for p in fin])*P**(2 if t0 else 1)
    G *= (-1)**(no*(nc-len(Xs)))*(-1 if t8 else 1)/(a1-a2)
    for (p, u), (q, v) in itertools.combinations(ch+[(-2, sp.Integer(0))]+[(2, P) for P in Xs], 2): G *= (u-v)**(-p*q)
    ys = [sp.Symbol('y%d' % i) for i in range(len(Xs))]; col = [zs[n] for n in range(2) if kept[n]]+ys
    H = [(1/col[1]**2-1/col[0]**2, G)]
    for u, P in zip(ys, Xs): H = [(2*sp.diff(d, u), g) for d, g in H]+[(d, sp.diff(g, P)) for d, g in H]
    x = fz(coef*sg*sum(d.subs(dict(zip(ys, Xs)))*g for d, g in H))
    if w in Xs: x = avg_out(x, w, c4)
    if s in Xs: x = avg_in(x, s, c1)
    return x
CFG = {'00': ((1, 1), []), '1A': ((1, 0), [w]), '2A': ((0, 1), [w]), '1B': ((1, 0), [s]), '2B': ((0, 1), [s]), 'AB': ((0, 0), [w, s])}
O = {k: [form(kp, X, v) for v in range(4)] for k, (kp, X) in CFG.items()}
assert O['00'][:2] == [0, 0] and fz(O['00'][2]-(a1+a2)/(a1-a2)) == 0 and fz(O['00'][3]-O['00'][2]) == 0       # = -coth(x/2) d(strip length)
print('2  xi^1 disc: both changers on phi gives coth(x/2) d(strip length)')

# ------------------------------------------------ 3. three-leg blobs: maps of phi (kappa), gauge parameter (g), psi (l)
def om_phi(X, Y, dX, dY):                              # wall forms, all three phi attached -> pair kept; retained leg at infinity
    r, dr, C = X+Y, dX+dY, lambda u: 2/u; t_ = X/r; o12 = -C(r)*dY+C(Y)*dr; o23 = C(r)*dX-C(X)*dr
    return {(1, 2): o12, (1, 3): C(Y)*dX-C(X)*dY, (2, 3): o23, (1, 4): o12-2*(r/X-1+r/Y)*dY/Y, (3, 4): o23+2*(r/X-1+r/Y)*dX/X,
            (2, 4): o12-2*(1/t_+t_-1)*dr/r}
def om_gauge(u, v, C, du, dv):                         # gauge parameter c dxi e^-2phi at 0 (L), phi at u>v
    d = u-v
    return {'uv': 0, 'uL': -2*dv/d, 'vL': -2*du/d, 'L4': -2*dv/d-2*(u-C)*(du-dv)/d**2,
            'u4': -2*((u*u-u*v+v*v)/(v*v*d)+C/v**2)*dv, 'v4': -2*((u*u-u*v+v*v)/(u*u*d)-C/u**2)*du}
# path independence of the phi walls: 12->14 against 13->14, and 12->24 against 23->24
x_, y_, dx_, dy_ = sp.symbols('x y dx dy', positive=True); r_ = x_+y_; W_ = om_phi(x_, y_, dx_, dy_)
assert sp.simplify(W_[1, 4]-(W_[1, 3]-2*(1-x_/r_+x_/y_)*dy_/y_)) == 0
assert sp.simplify(W_[2, 4]-(W_[2, 3]-2*(x_/r_-r_/y_)*(dx_+dy_)/r_)) == 0
# gauge-parameter walls agree with the xi^1 disc (b_0 xi^1 = gauge parameter): same V4 0-forms up to the common phi-phi one
u_, v_ = sp.symbols('u v'); dil = om_gauge(u_, v_, c4, u_, v_)
for k, n in (('u4', '1A'), ('v4', '2A'), ('uL', '1B'), ('vL', '2B'), ('L4', 'AB')):
    assert fz(dil[k]-(O[n][2]-O['00'][2]).subs({a1: u_, a2: v_}, simultaneous=True)) == 0, k
print('3  blob walls: path independent; gauge-parameter walls = xi^1 disc 0-forms')

# ------------------------------------------------ 4. the sum, for arbitrary q(t), c(t) and weights
t = sp.symbols('t', positive=True); Lq, dLq, c, dc = sp.symbols('Lq dLq c dc')   # log q, (log q)', centre, centre'
D = lambda e: sp.diff(e, t)+dLq*sp.diff(e, Lq)+dc*sp.diff(e, c)
pos = {1: sp.Integer(0), 2: t, 3: sp.Integer(1)}; key = lambda a, b: (min(a, b), max(a, b))
def rows(pw):
    """dt-integrands (t from 0 to 1) of W, z/2, kappa (pair integral inside the blob included), g, l"""
    W = Z = 0
    for i in (1, 2, 3):                                # legs (4,i) sewn; i=2: the two phi on opposite edges
        o = [k for k in (1, 2, 3) if k != i]; hi, lw = (o[0], o[1]) if i == 3 else (o[1], o[0]); A, B = pos[hi]-pos[i], pos[lw]-pos[i]
        C4 = c-pos[i]; C1 = {1: c/t, 2: (t-c)/(t*(1-t)), 3: -(1-c)/(1-t)}[i]; l0 = sp.log({1: t, 2: t*(1-t), 3: 1-t}[i])-Lq; l4 = -Lq
        nm = {key(hi, lw): '00', key(hi, 4): '1A', key(lw, 4): '2A', key(hi, i): '1B', key(lw, i): '2B', key(i, 4): 'AB'}
        sub = lambda e: sp.sympify(e).subs({a1: A, a2: B, c4: C4, c1: C1}, simultaneous=True)
        sgn = (-1 if i == 2 else 1)*(1 if i == 3 else -1); dx = D(sp.log(A/B*(-1 if i == 2 else 1)))
        W += sgn*(8*A*B/(A-B)**2*(-l0-l4)*dx+sum(q*(sub(gT[nm[k]])*D(-l0-l4)+sub(gx[nm[k]])*dx) for k, q in pw.items()))
        Z += sgn*R(1, 2)*sum(q*sum(sub(O[nm[k]][v])*D(e) for v, e in enumerate((A, B, l0, l4))) for k, q in pw.items())
    r = sp.exp(-Lq); X, Y = r*t, r*(1-t); dX, dY = D(X), D(Y); om = om_phi(X, Y, dX, dY)
    beta = (2/Y+1/(X+Y))*dX-(2/X+1/(X+Y))*dY           # primitive of the pair contractions inside the blob; FP = int beta - 2 log tau
    K = -(sum(q*om[k] for k, q in pw.items())-beta); G = l_ = beta
    for i in (1, 2, 3):
        o = [k for k in (1, 2, 3) if k != i]; hi, lw = o[1], o[0]; u, v, C = r*(pos[hi]-pos[i]), r*(pos[lw]-pos[i]), r*(c-pos[i]); du, dv = D(u), D(v)
        oo = om_gauge(u, v, C, du, dv); n2 = {key(hi, lw): 'uv', key(hi, i): 'uL', key(lw, i): 'vL', key(i, 4): 'L4', key(hi, 4): 'u4', key(lw, 4): 'v4'}
        G += (1 if i != 2 else -1)*sum(q*oo[n2[k]] for k, q in pw.items())
        l_ += (1 if i != 2 else -1)*(-R(1, 2))*(u+v)/(u-v)*(du/u+dv/v)        # psi at 0, changer on either phi with weight 1/2
    return W, Z, K, G, l_
q4 = R(1, 4); HALF = [{(1, 3): q4, (1, 4): q4, (2, 3): q4, (2, 4): q4}, {(1, 2): q4, (1, 3): q4, (2, 4): q4, (3, 4): q4}]
al, ab = sp.symbols('alpha abar'); gam = R(1, 2)-al-ab; GEN = {(1, 2): al, (3, 4): al, (2, 3): ab, (1, 4): ab, (1, 3): gam, (2, 4): gam}
rw = rows(GEN); tot = sp.expand(sp.expand_log(rw[0]-rw[1]-12*rw[2]+rw[3], force=True)); lin = lambda e, v: sp.simplify(e.coeff(v))
refl = lambda e: e.subs({t: 1-t, c: 1-c, dLq: -dLq}, simultaneous=True)
assert sp.simplify(lin(tot, al)+refl(lin(tot, ab))) == 0
T0 = sp.expand(tot.subs({al: 0, ab: 0})+(lin(tot, ab)*q4)); cf = {k: sp.factor(lin(T0, k)) for k in (Lq, dLq, c, dc)}    # first-half weights
rest = sp.expand(sp.expand_log(sp.simplify(T0-Lq*cf[Lq]-dLq*cf[dLq]), force=True)); assert cf[c] == 0 and cf[dc] == 0 and not rest.has(c)
assert sp.simplify(sp.diff(cf[dLq], t)-cf[Lq]) == 0
Lt, Lu = sp.log(t), sp.log(1-t)
B = cf[dLq]; fr = sp.lambdify(t, rest+11/t+11/(1-t), 'mpmath'); mp.mp.dps = 30
bd = sp.limit(B*(-(1-t)/2), t, 1, '-')-sp.limit(B*(-t/2), t, 0, '+')      # log q = -t/2, -(1-t)/2 at the ends (sewing: pair midpoints)
I = mp.quad(fr, [mp.mpf(10)**-14, 1e-6, 1e-3, .1, .5, .9, .999, 1-mp.mpf(10)**-6, 1-mp.mpf(10)**-14])
# exact primitive of the rest
prim = sp.symbols('k0:9'); xl, yl = sp.symbols('xl yl')
basis = [1/t, 1/(1-t), Lt/t, Lu/(1-t), Lt/(1-t), Lu/t, t, Lt*t, Lu*t]; extra = [Lt, Lu]; k2 = sp.symbols('m0:2')
H = sum(a*b for a, b in zip(prim, basis))+sum(a*b for a, b in zip(k2, extra))
eq = sp.expand(sp.expand_log(sp.simplify(sp.expand((sp.diff(H, t)-rest)*t**2*(1-t)**2)), force=True).replace(sp.log, lambda z: xl if z == t else yl))
sol = sp.solve(sp.Poly(eq, t, xl, yl).coeffs(), list(prim)+list(k2), dict=True)
assert sol
if True:
    H = sp.expand(H.subs(sol[0]).subs({k: 0 for k in list(prim)+list(k2)})); h1, h2 = fz(H.coeff(Lt)), fz(H.coeff(Lu)); assert fz(H-h1*Lt-h2*Lu) == 0
    print('   primitive of the rest: (%s) log t + (%s) log(1-t)' % (h1, h2))
    assert h1.subs(t, 0) == -11 and h2.subs(t, 1) == 11          # the 22 log tau owed by the three maps
    hi, lo = fz(h1*(t-1)).subs(t, 1), -fz(h2*t).subs(t, 0); assert hi-lo+bd == 0
print('4  any weights: remainder 0.  c(t), c\'(t) drop out.  log q terms = d[B log q], ends', bd, '; rest', mp.nstr(I, 12), ' => Delta =', mp.nstr(I+bd, 3))
assert abs(I+int(bd)) < 1e-8
lp = sp.simplify(sp.expand(rw[4]))

# ------------------------------------------------ 5. Ramond row, unequal weights
# Ramond strip: 16 psi, changer on the strip kills the massless trace, so the row is the total derivative of coth * strip length; its ends cancel
fR = lambda k, j, P: (P/k+1)*(k/j+1)/(P/j+1)*(P-j)*k/((P-k)*(k-j))             # theta_2 version of first(), leading term
for k, j in ((a1, a2), (a2, a1)): assert fz(avg_out(fR(k, j, w), w, 0)-(k+j)/(k-j)*1) == 0
def endR(v):
    Q = mp.log(mp.sqrt(1-v+v*v)); return (1+v)/(1-v)*(-mp.log(v)+2*Q)+(2-v)/v*(-mp.log(1-v)+2*Q)-(1-2*v)*(-mp.log(v*(1-v))+2*Q)
assert abs(endR(mp.mpf(10)**-8)) < 1e-6
print('5  Ramond row of W: 0 (ends of coth x strip length cancel between same-edge and opposite-edge pairs)')
# unequal collision weights P,1-P (first, second leg in cyclic order), auxiliary exchange NOT included
P = sp.symbols('P'); Q = 1-P; UNEQ = [{(1, 3): P*P, (1, 4): P*Q, (2, 3): P*Q, (2, 4): Q*Q}, {(2, 4): P*P, (1, 2): P*Q, (3, 4): P*Q, (1, 3): Q*Q}]
tt = []
for p in UNEQ: r_ = rows(p); tt.append(sp.expand(sp.expand_log(r_[0]-r_[1]-12*r_[2]+r_[3], force=True)))
two = tt[0]+refl(tt[1]); assert sp.simplify(sp.expand_log(two-two.subs(P, R(1, 2)), force=True)) == 0
print('6  weights P,1-P: the sum without xi^1 exchange does not depend on P, and has no log')

# ------------------------------------------------ 6. numbers in two blobs, each row separately, and controls
def numbers(q, cen, pw):
    f = [sp.lambdify(t, [sp.expand_log(e, force=True).subs({dLq: sp.diff(sp.log(q), t), dc: sp.diff(cen, t)}).subs({Lq: sp.log(q), c: cen}) for e in rows(p)], 'mpmath') for p in pw]
    mp.mp.dps = 20; out = []; e = mp.mpf(10)**-7
    for k, lg in enumerate((0, 0, 2, 2, 2)):           # + 2 log tau for the three maps
        h = lambda u: (f[0](mp.e**u)[k]+f[1](1-mp.e**u)[k])*mp.e**u
        out.append(mp.quad(h, [mp.log(e), -9, -5, -2.5, mp.log(.5)])+lg*mp.log(e))
    return out
q_ = sp.sqrt(1-t+t**2); cm = R(1, 2)+q4*t*(1-t)*(1-2*t)
for name, q, cen in (('I ', q_, cm), ('II', q_*(1+R(17, 10)*t**2*(1-t)**2), cm+R(23, 10)*(t*(1-t))**2*(1-2*t))):
    W, Z, K, G, l_ = numbers(q, cen, HALF); print('7  %s kappa %.5f  l %.5f  g %.5f  z/2 %.5f | W %.5f  12k-16l-g+z/2 %.5f  Delta %.1e' % (name, K, l_, G, Z, W, 12*K-16*l_-G+Z, W-12*K+16*l_+G-Z))
    print('      controls: no xi^1 %.2f, no gauge volume %.2f, neither %.2f' % (W-12*K+G, W-12*K-Z, W-12*K)); assert abs(W-12*K+16*l_+G-Z) < 1e-4
    lK = lambda v: float(sp.log(q).subs(t, v)); ka = np.log(2)-.5+float(mp.quad(lambda v: (1+1/(1-v)**2)*lK(v), [0, .5]))*2-3*lK(.5)
    assert abs(ka-K) < 1e-5                            # D397's K(rho) with constant log 2 - 1/2 in place of 1: changer on the retained leg
print('all checks passed')
