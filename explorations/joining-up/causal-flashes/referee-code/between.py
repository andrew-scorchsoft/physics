"""Referee's code. Shares nothing with ../scripts.
1. (7) as an identity between any Hermitian matrices.  2. (6) on a position grid.
3. Causality when someone (M) acts part-way through a flash.  N sees O, M acts on another mode.
   A flash is a list of field pieces in time order: E1, E2, then C1, C2. M acts after some of them."""
import numpy as np
from scipy.linalg import expm
rng = np.random.default_rng(11); dg = lambda z: z.conj().T
herm = lambda n: (lambda z: z + dg(z))(rng.normal(size=(n, n)) + 1j*rng.normal(size=(n, n)))
C, E, O = herm(9), herm(9), herm(9); B = (C + 1j*E)/2; d = .37; I = np.eye(9); cm = lambda x, y: x@y - y@x
Ks = [(d*I + B)/2]*2 + [(d*I - B)/2**.5]; H = (C@E + E@C)/8
kap = .5*sum(dg(k)@k for k in Ks) + 1j*H
L = sum(dg(k)@O@k for k in Ks) - O@kap - dg(kap)@O
R = -cm(E, cm(E, O))/8 - cm(C, cm(C, O))/8 + .25j*(E@cm(C, O) + cm(C, O)@E)
print("1. (7), random Hermitian C, E, O:", f"{abs(L - R).max():.1e}", "  trace lost:", f"{abs(sum(dg(k)@k for k in Ks) - kap - dg(kap)).max():.1e}")
tk = d*d/2*I + (C@C + E@E)/8 + .25j*C@E
print("   kappa equals d^2/2 + (C^2+E^2)/8 + (i/4) C E, that is E strictly before C:", f"{abs(kap - tk).max():.1e}")
# (6): receiver in an arbitrary state on a q-grid; W shifts q by +-s h
q = np.linspace(-14, 14, 4001); psi = np.exp(-(q - .7)**2/1.3 + .8j*q)*(1 + .5*q); psi /= np.sqrt(np.sum(abs(psi)**2)); lam, h = .05, .9
for d in (.5, .1):
    s = (2*lam/d)**.5; sh = lambda t: np.interp(q - t*s*h, q, psi.real) + 1j*np.interp(q - t*s*h, q, psi.imag)
    q2 = sum(np.sum(abs(sh(t))**2*q*q) for t in (1, -1)) - 2*np.sum(abs(psi)**2*q*q); q1 = sum(np.sum(abs(sh(t))**2*q) for t in (1, -1)) - 2*np.sum(abs(psi)**2*q)
    print(f"2. d={d}: per unit (d+B)+(d+B)/4, <q^2> moves by {q2:.6f}, wanted 4 lambda h^2/d = {4*lam*h*h/d:.6f}; <q> by {q1:.1e}")
# 3.
D = 20; a = np.diag(np.sqrt(np.arange(1., D)), 1); Q, P = (a + a.T)/2**.5, (a - a.T)/(1j*2**.5); one = np.eye(D)
qn, pn, qm, pm = np.kron(Q, one), np.kron(P, one), np.kron(one, Q), np.kron(one, P); I = np.eye(D*D)
O = expm(1j*(.31*qn + .22*pn))
coh = lambda z: expm(z*a.T - np.conj(z)*a)[:, 0]
v = np.kron(coh(.3 + .2j), coh(-.2 + .4j)) + .6*np.kron(coh(-.1j), coh(.5)); v /= np.linalg.norm(v)
d = .3
def change(pieces, M, slot, with_H=True, see=1.):
    """pieces: list of (operator, 'E' or 'C') in time order; M acts after `slot` of them. see: average phase that the push puts on O_1."""
    k = lambda x: {'E': .5j, 'C': .5}[x[1]]
    psi0 = M@v
    # first-order click amplitude, with M in its place
    A = sum(k(p)*((M@(p[0]@v)) if i < slot else p[0]@psi0) for i, p in enumerate(pieces))
    # second-order no-click amplitude: time-ordered products of the pieces
    def ordered(i, j):                                      # earlier piece i, later piece j
        w = pieces[i][0]@(v if i < slot else psi0)
        if i < slot <= j: w = M@w
        w = pieces[j][0]@w
        return M@w if j < slot else w
    def sq(i):
        w = pieces[i][0]@(v if i < slot else psi0); w = pieces[i][0]@w; return M@w if i < slot else w
    N = d*d/2*psi0; n = len(pieces)
    for i in range(n):
        N = N + sq(i)/8
        for j in range(i + 1, n):
            same = pieces[i][1] == pieces[j][1]
            if same: N = N + ordered(i, j)/4                # C^2 and E^2, time ordered
            elif with_H: N = N + .25j*ordered(i, j)         # (i/4) C E
            else:                                           # H left out: kappa = B+B/2 has (i/8)[C,E]; written with M in place it can't be ordered
                e, c = i, j; cEo = ordered(i, j)            # C after E
                w = pieces[j][0]@v                          # E after C, wrong order, M last or first by slot
                w = pieces[i][0]@w; w = M@w if slot > i else pieces[i][0]@(pieces[j][0]@psi0); N = N + .125j*(cEo - w)
    ex = lambda x, y: np.vdot(x, O@y)
    plus, minus = d*psi0 + A, d*psi0 - A
    return .5*see*ex(plus, plus) + .5*ex(minus, minus) - ex(psi0, N) - ex(N, psi0)
Ms = [np.eye(D*D), expm(1j*.7*qm), expm(1j*(.5*pm - .4*qm)), expm(.3j*(qm@pm + pm@qm))]
def spread(*a, **k): r = [change(a[0], M, a[1], **k) for M in Ms]; return max(abs(x - r[0]) for x in r), abs(r[0])
E1, E2, C1, C2 = .8*pm + .5*pn, .6*qm - .3*qn, .9*qn + .4*qm + .2*pm, .7*qn + .5*pn - .3*pm
print("3. N's reading must not depend on what M does. Columns: largest change made by M | the reading itself")
f = lambda t, x: print(f"   {t:74s} {x[0]:.1e} | {x[1]:.3f}")
f("M after E, before C. N feels C, not the push", spread([(E1, 'E'), (E2, 'E'), (C1, 'C')], 2))
f("same, M between two halves of C (M in the past of one, N the future of another)", spread([(E1, 'E'), (C1, 'C'), (C2, 'C')], 2))
f("M between two halves of E, N spacelike to C", spread([(E1, 'E'), (E2, 'E'), (.9*qm + .4*pm, 'C')], 1))
f("M before all of E and C, N feels neither C nor the push", spread([(E1, 'E'), (E2, 'E'), (.9*qm + .4*pm, 'C')], 0))
f("M after everything it can feel, N feels the push too", spread([(E1, 'E'), (E2, 'E'), (C1, 'C')], 3, see=.6))
print("   Checks that the test can fail:")
f("same as line 1 but H left out", spread([(E1, 'E'), (E2, 'E'), (C1, 'C')], 2, with_H=False))
f("M BEFORE E, and N feels C (M is then in N's past: a signal is allowed)", spread([(E1, 'E'), (C1, 'C')], 0))
f("M between E and C, N feels the push (M in N's past if M felt by C: allowed)", spread([(E1, 'E'), (C1, 'C')], 1, see=.6))
