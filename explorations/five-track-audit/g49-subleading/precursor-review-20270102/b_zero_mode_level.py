"""L0=0 Ramond level with the averaged changer, and limits of the 'second derivation'.
States of picture -3/2 at L0=0, zero momentum:  |n>   = beta_0^n c e^{-3phi/2}S = c dxi..d^n xi e^{-(3/2+n)phi}S,
                                                c0|n> = same with c -> c dc.
X = c dxi + e^phi G_m + const [ deta e^{2phi} b + d(eta e^{2phi} b) ] (overall constant irrelevant).  X_0 keeps the w^0 term of X(w)state(0).
Nonzero exit on failure."""
import sympy as s, sys
bad = []
def chk(n, c):
    print('[%s] %s' % ('ok' if c else 'FAIL', n))
    if not c: bad.append(n)
w = s.symbols('w', positive=True); R = s.Rational
def dim(nc, n): return (-1 if nc == 1 else -1+0) + n*(n+1)//2 - R(1, 2)*(R(3, 2)+n)**2 + (R(3, 2)+n) + R(5, 8)
chk('|n> and c0|n> have weight 0', all(dim(k, n) == 0 for n in range(6) for k in (1, 2)))

# third term: g(w) = e^{2phi}b part, h(w) = eta part; the combination is g h' + (g h)'
def third(n, c0):
    g = w**(3+2*n-(2 if c0 else 1))                 # e^{2phi}e^{-(3/2+n)phi} ; b(w)c(0)~1/w, b(w)c dc(0)~c/w^2
    out = []
    for k in range(n+1):                            # eta uncontracted (k=0, regular) or contracted with d^k xi
        for j in range(3 if k == 0 else 1):
            h = w**j if k == 0 else w**(-k-1)
            e = s.expand(s.simplify(g*s.diff(h, w)+s.diff(g*h, w)))
            if e != 0: out.append((s.degree(e, w) if e.has(w) else 0, e))
    return out
def powers(n, c0):
    m = R(3, 2)+n-R(1, 2)                           # e^phi ; psi S ~ w^-1/2 ; dX regular (no momentum)
    cx = (2 if c0 else 1)                           # c(w)c(0) ~ w, c(w)c dc(0) ~ w^2 ; dxi regular
    return m, cx, third(n, c0)
for n in range(6):
    for c0 in (False, True):
        m, cx, t = powers(n, c0); zero = [e for p, e in t if p == 0]
        low = min([p for p, _ in t])
        if n < 3: print('   n=%d c0=%d  matter w^%s  c dxi w^%s  b-term lowest w^%s, w^0 part %s' % (n, c0, m, cx, low, zero))
        chk('no pole, matter and c dxi vanish (n=%d c0=%d)' % (n, c0), min(m, cx) >= 1 and low >= 0)
        if not c0: chk('X_0|n=%d> = 0' % n, not zero)
        else: chk('X_0 c0|n=%d> %s 0' % (n, '!=' if n < 2 else '='), bool(zero) == (n < 2))
chk('b e^{2phi} term on c e^{-3phi/2}S starts at w^1, not w^2', min(p for p, _ in third(0, False)) == 1)
# X_0 c0|0> ~ c eta e^{phi/2}S = gamma_0|c>, X_0 c0|1> ~ c e^{-phi/2}S = |c>: neither contains c_0, so b_0 X_0 = 0 on the level.

print('--- section 3')
t, u, e = s.symbols('t u epsilon', positive=True)
F = -8*s.pi*s.cot(u); chk('d_u F_t = 8 pi csc^2', s.simplify(s.diff(F, u)-8*s.pi/s.sin(u)**2) == 0)
chi = e*t*s.sin(2*u); a, b = s.diff(chi, t), s.diff(chi, u)
chk('closed, reflection-odd shift of F_t allowed if F_u may depend on t',
    s.simplify(s.diff(a, u)-s.diff(b, t)) == 0 and s.simplify(a.subs(u, s.pi-u)+a) == 0 and a != 0)
u0, TM, A = s.symbols('u0 T_M A', positive=True); up = s.symbols('up')
P = F/s.pi*(TM-A-s.log(s.sin(u)))                   # primitive: d/du P = 8csc^2 (T_M-T_*) + 8cot^2
chk('by parts: int H_V dt du = edges - 8J', s.simplify(s.diff(P, u)-8/s.sin(u)**2*(TM-A-s.log(s.sin(u)))-8*s.cot(u)**2) == 0)
chk('edges = 16 cot u0 (T_M-T_*(u0))', s.simplify(P.subs(u, s.pi-u0)-P.subs(u, u0)-16*s.cot(u0)*(TM-A-s.log(s.sin(u0)))) == 0)
L = s.symbols('L', positive=True); J = 2*L-1/(2*L)-s.pi+4*s.atan(1/(2*L)); uu = 2*s.atan(1/(2*L))
chk('12J = 24L-12pi, 12J+4(pi-2u0) = 24L-8pi', s.limit(12*J-24*L, L, s.oo) == -12*s.pi and s.limit(12*J+4*(s.pi-2*uu)-24*L, L, s.oo) == -8*s.pi)
print('FAIL %s' % bad if bad else 'PASS'); sys.exit(bool(bad))
