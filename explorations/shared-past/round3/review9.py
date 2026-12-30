"""Referee's own checks of CLOCK-OBSERVER.md. Written without opening clock_observer.py.
Run: OPENBLAS_NUM_THREADS=1 python review9.py   (about ten seconds; needs numpy and cvxpy)

Main tool. Everything outside the joint test = the clock + everyone who has looked at it.
The best gap is the trace norm of the block between the two halves of the sign:
  X[(i,r),(j,s)] = (2/M) tr[ A_s^dag  E_{i->j}( A_r rho_i ) ],   D = ||X||_1
where A_r are the stamp's operators on the clock and E is running plus being looked at."""
import numpy as np, itertools, time
rng = np.random.default_rng(9); T0 = time.time()
nn = lambda X: np.linalg.svd(X, compute_uv=False).sum()
def head(s): print(f"\n== {s}   [{time.time()-T0:.0f}s]")
def psd_sqrt(a):
    w, v = np.linalg.eigh((a+a.conj().T)/2); return (v*np.sqrt(np.clip(w, 0, None)))@v.conj().T
def fid(a, b): return nn(psd_sqrt(a)@psd_sqrt(b))
def turn(N, t):
    """Run an N-hand wheel for t ticks, in the hand basis. Levels 0..N-1."""
    n = np.arange(N); F = np.exp(2j*np.pi*np.outer(n, n)/N)/np.sqrt(N)
    return F@np.diag(np.exp(-2j*np.pi*n*t/N))@F.conj().T
def gap(times, sign, A, phi, look, horizon):
    """times: stamp moments; look: list of (moment, matrix multiplying the hand density matrix)."""
    N = len(phi); M = len(times); R = len(A)
    ev = sorted(look, key=lambda x: x[0])
    def run(X, a, b):                     # X: (...,N,N); looks in (a,b]
        t = a
        for m, G in ev:
            if a < m-1e-9 and m <= b+1e-9:
                U = turn(N, m-t); X = (U@X@U.conj().T)*G; t = m
        U = turn(N, b-t); return U@X@U.conj().T
    P = [i for i in range(M) if sign[i] > 0]; Q = [i for i in range(M) if sign[i] < 0]
    B = np.zeros((len(P)*R, len(Q)*R), complex); rho0 = np.outer(phi, np.conj(phi)).astype(complex)
    for a, i in enumerate(P):
        for b, j in enumerate(Q):
            f, l = min(times[i], times[j]), max(times[i], times[j])
            Y = run(np.einsum('rab,bc->rac', A, run(rho0, 0., f)), f, l)
            C = np.einsum('rab,sab->rs', Y, A.conj())       # first event on the ket side
            if times[i] > times[j]: C = C.conj().T
            B[a*R:(a+1)*R, b*R:(b+1)*R] = C
    return 2/M*nn(B)
def reading(N): return np.array([np.diag(np.eye(N)[m]) for m in range(N)]).astype(complex)
def sharp(N, k=0): return np.eye(N)[k].astype(complex)
assert np.allclose(turn(5, 1)@sharp(5, 0), sharp(5, 1))

head("2a. No which-slot trace: random hand, random shift-symmetric rows; irregular rows as control")
w = 0
for _ in range(300):
    N = rng.integers(2, 9); phi = rng.normal(size=N)+1j*rng.normal(size=N); phi /= np.linalg.norm(phi)
    lam = rng.dirichlet(np.ones(N)); F = np.fft.fft(np.eye(N))/np.sqrt(N)
    r = np.sqrt(lam)[:, None]*F*np.sqrt(N)           # r[:,a]: <r_a|r_b> depends on a-b only
    s = []
    for i in range(N):
        psi = np.array([phi[k]*r[:, (i+k) % N] for k in range(N)]); s.append(psi@psi.conj().T)
    w = max(w, max(np.abs(x-s[0]).max() for x in s))
print(f"largest change of the clock's state between slots: {w:.1e}")
for c in (2, 4, 8, 16):                               # rows with one label for c hands, clock blurred over c hands
    N = 4*c; best = 1
    def st(i):
        psi = np.zeros((N, 4)); [psi.__setitem__((k, ((i+k) % N)//c), 1/np.sqrt(c)) for k in range(c)]; return psi@psi.T
    S = [st(i) for i in range(c)]
    for _ in range(300):
        z = rng.permutation([1]*(c//2)+[-1]*(c//2)); best = min(best, fid(sum(S[i] for i in range(c) if z[i] > 0)*2/c, sum(S[i] for i in range(c) if z[i] < 0)*2/c))
    k0 = c//2
    irr = 1/np.sqrt(c)
    print(f"  coarse row, {c} hands per label, hand blurred over {c}: worst sign tried D={best:.3f};  irregular row can reach {irr:.3f}")

head("2b. Is energy conserved? Step operator against the true energy H_S+H_C, levels 0,1,2,...")
N = 6; n = np.arange(N); F = np.exp(2j*np.pi*np.outer(n, n)/N)/np.sqrt(N)
Hc = F@np.diag(n)@F.conj().T; Hs = F.conj()@np.diag(n)@F.T     # signal runs the other way
V = np.zeros((N**3, N**3))
for i, k, r in itertools.product(range(N), repeat=3): V[(i*N+k)*N+(r+i+k) % N, (i*N+k)*N+r] = 1
H = np.kron(np.kron(Hs, np.eye(N))+np.kron(np.eye(N), Hc), np.eye(N)); step = np.kron(np.kron(turn(N, 1).T, turn(N, 1)), np.eye(N))
print(f"commutes with one-slot step: {np.abs(V@step-step@V).max():.1e};  norm of commutator with the energy itself: {np.linalg.norm(V@H-H@V,2):.2f} quanta")
print("Strictly energy-conserving stamp, signal with L levels above its ground state, wheel N=4:")
def strict(N, L, M=None):
    M = M or N; big = L+2*N; lv = np.arange(N, N+L)
    # clock n -> (n+m)%N, signal level p -> p-(change), row records m (row energy constant)
    f = np.exp(-2j*np.pi*np.outer(np.arange(N), np.arange(N))/N)/np.sqrt(N)
    phi = f[:, 0]*0+1/np.sqrt(N)                       # sharp hand 0 in the level basis
    out = []
    for i in range(M):
        s = np.zeros(big, complex); s[lv] = np.exp(2j*np.pi*lv*i/N)/np.sqrt(L)   # slot i, times modulo the wheel
        T = np.zeros((big, N, N), complex)             # signal, clock, row
        for m in range(N):
            for a in range(N):
                b = (a+m) % N; T[:, b, m] += np.roll(s, -(b-a))*phi[a]/np.sqrt(N)
        out.append(T)
    return out
for L in (8, 16, 64):
    v = strict(4, L); sg = [np.einsum('sar,sbr->ab', x, x.conj()) for x in v]
    # does the row, read in its time basis, show slot+hand?  (row labels m -> Fourier)
    W = np.exp(2j*np.pi*np.outer(np.arange(4), np.arange(4))/4)/2
    ok = np.mean([max((np.abs(np.einsum('sam,mr->sar', x, W))**2).sum((0, 1))) for x in v])
    print(f"  L={L:3d}: change of clock state between slots {max(np.abs(x-sg[0]).max() for x in sg):.1e}, row reads the right slot with chance {ok:.4f}")

head("2c. D>=2p-1, and the sentence after it")
w = 1
for _ in range(1500):
    N = 6; p = rng.dirichlet(np.ones(N)*rng.choice([.1, .3])); phi = np.sqrt(p)
    r = rng.normal(size=(3, N))+1j*rng.normal(size=(3, N)); r /= np.linalg.norm(r, axis=0); z = rng.permutation([1, 1, 1, -1, -1, -1])
    S = []
    for i in range(N):
        psi = np.array([phi[k]*r[:, (i+k) % N] for k in range(N)]); S.append(psi@psi.conj().T)
    w = min(w, fid(sum(S[i] for i in range(N) if z[i] > 0)/3, sum(S[i] for i in range(N) if z[i] < 0)/3)-(2*p.max()-1))
print(f"smallest D-(2p-1) in 1,500 random cases: {w:.4f}")
r = np.array([[1, 0, 1, 0], [0, 1, 0, 0], [0, 0, 0, 1.]]); S = []
for i in (0, 1):
    psi = np.array([np.sqrt(.5)*r[:, i+k] if k in (0, 2) else 0*r[:, 0] for k in range(4)]); S.append(psi@psi.T)
print(f"Counterexample to 'costs at most 2 eta': two slots, hand 0 or 2, rows r0=r2, r1, r3 orthogonal: eta=0, D={fid(*S):.3f}")

head("3. Dimension count, N levels, M slots")
for N, M in ((2, 5), (3, 9), (4, 16)):
    best = 0                                           # pretty-good and best-known bound by random conserving stamps
    q = np.zeros((N, N))
    # joint law of (first level, last level) whose difference is even over 2N-1 values
    for m in range(-(N-1), N):
        a = [x for x in range(N) if 0 <= x+m < N]
        for x in a: q[x, x+m] += 1/(2*N-1)/len(a)
    st = [np.array([[np.sqrt(q[a, b])*np.exp(2j*np.pi*i*(b-a)/M) for b in range(N)] for a in range(N)]).ravel() for i in range(M)]
    G = sum(np.outer(x, x.conj()) for x in st); wv, vv = np.linalg.eigh(G); inv = (vv[:, wv > 1e-9]*wv[wv > 1e-9]**-.5)@vv[:, wv > 1e-9].conj().T
    P = np.mean([abs(x.conj()@inv@x)**2 for x in st]); rank = (wv > 1e-9).sum()
    for _ in range(300):
        q2 = rng.dirichlet(np.ones(N*N)*.5).reshape(N, N); s2 = [np.array([[np.sqrt(q2[a, b])*np.exp(2j*np.pi*i*(b-a)/M) for b in range(N)] for a in range(N)]).ravel() for i in range(M)]
        g = np.array([[x.conj()@y for y in s2] for x in s2]); best = max(best, (np.abs(np.diag(psd_sqrt(g)))**2).mean())
    print(f"  N={N} M={M}: rank {rank}, success {P:.4f}, (2N-1)/M={(2*N-1)/M:.4f}, best of 300 random {best:.4f}; hand afterwards is evenly spread (levels fully marked)")

head("5. On and between ticks: whole state of clock + watchers, own simulation")
def ideal(N, g=0.): return np.full((N, N), g)+(1-g)*np.eye(N)
for N in (2, 3, 4, 5):
    A = reading(N); row = []
    for ticks, T, g in ((2, 2, 0), (4, 2, 0), (2, 3, .4)):
        t = [(a+(f+.5)/T) for a in range(ticks) for f in range(T)]; z = np.repeat(np.tile([1, -1], ticks//2), T)
        D = gap(t, z, A, sharp(N), [(float(m), ideal(N, g)) for m in range(1, ticks+1)], ticks); row.append((D, 1-(1-g)/3*(1-1/N**2)))
    on = gap([0, 1, 2, 3], [1, -1, 1, -1], A, sharp(N), [(float(m), ideal(N)) for m in range(1, 5)], 4)
    h = gap([.5, 1.5], [1, -1], A, sharp(N), [(1., ideal(N)), (2., ideal(N))], 2)
    print(f"  N={N}: on ticks {on:.4f} | between, 2 ticks {row[0][0]:.4f}, 4 ticks {row[1][0]:.4f} (formula {row[0][1]:.4f}) | copies g=.4 {row[2][0]:.4f} ({row[2][1]:.4f}) | ALL events exactly halfway {h:.4f}")
x = np.arange(-20000, 20000)+.5; print(f"  many hands, halfway: D -> {np.sum(np.sinc(x)**4):.4f}, so a loss of 2/3, not 1/3")
v = .5; G = (1-v)*np.eye(4)+v; Y = np.linalg.cholesky(G); pr = [np.outer(y, y) for y in Y]
print(f"  'D=v^K': v^K=0.5 with two ticks gives {fid(pr[0],pr[1]):.3f}, with four {fid((pr[0]+pr[1])/2,(pr[2]+pr[3])/2):.3f}")

head("5'. A finer hand, looked at only in blocks. No waiting, events at every slot")
for N, T in ((2, 2), (2, 4), (3, 3), (4, 3)):
    K = N*T; blk = np.equal.outer(np.arange(K)//T, np.arange(K)//T).astype(float); t = np.arange(2*T); z = np.repeat([1, -1], T)
    D = gap(t, z, reading(K), sharp(K, T//2), [(float(m), blk) for m in range(1, 2*T+1)], 2*T)
    print(f"  {N} public ticks, {T} slots each, {K} hand positions: D={D:.6f}   (plain clock with {N} hands: {1-(1-1/N**2)/3:.4f})")
print("  Events at truly arbitrary moments: chance that the public (block) hand is ever seen out of place")
def seen(N, T):
    """Hand starts mid-block. Read at fraction f of a fine tick, found at m, then at n on the next fine tick."""
    K = N*T; n = np.arange(K); amp = lambda x: np.abs(np.exp(2j*np.pi*np.outer(x, n)/K).mean(1))**2; fs = (np.arange(8)+.5)/8
    jog = np.abs((n+K//2) % K-K//2) > T//2
    return np.mean([sum(amp(f-n)[m]*amp(m-f-n)[jog].sum() for m in range(K)) for f in fs])
for T in (1, 3, 5, 9, 17, 33): print(f"    hand {T:2d} times finer: {seen(4,T):.4f}")

head("5''. Best possible stamp that isn't told the fraction of the tick (semidefinite programme)")
import cvxpy as cp
def pieces(N, nf=8):
    C0 = np.zeros((N*N, N*N), complex); C1 = C0.copy()                      # (input) x (output)
    for f in (np.arange(nf)+.5)/nf:
        for t in range(N):
            v = turn(N, t+f)@sharp(N); P = np.outer(v, v.conj()); C0 += np.kron(P.T, P)/nf
            if t == 0: C1 += np.kron(P.T, np.eye(N))/nf
    n = np.arange(N); F = np.exp(2j*np.pi*np.outer(n, n)/N)/np.sqrt(N)
    B = [N*np.kron(np.outer(F[:, a], F[:, a].conj()).conj(), np.eye(N)) for a in n]   # probabilities add to one, level by level
    return C0, C1, B
for N in (2, 3, 4):
    C0, C1, B = pieces(N); J = cp.Variable((N*N, N*N), hermitian=True); tr = lambda C: cp.real(cp.trace(C@J))
    con = [J >> 0]+[tr(b) == 1 for b in B]; opt = dict(solver='CLARABEL')
    prob = np.array([[np.abs(np.exp(2j*np.pi*(f-m)*np.arange(N)/N).mean())**2 for m in range(N)] for f in (np.arange(8)+.5)/8]).mean(0)
    def best(g): cp.Problem(cp.Maximize(tr(C0)), con+[tr(C1) >= g]).solve(**opt); return tr(C0).value
    cp.Problem(cp.Maximize(tr(C1)+1e-4*tr(C0)), con).solve(**opt); gm, b = tr(C1).value, tr(C0).value
    print(f"  N={N}: plain reading names the tick {prob.max():.3f}, D={1-(1-1/N**2)/3:.4f}; best stamp naming it as well: D={best(prob.max()):.4f}; best naming possible {gm:.3f}, D there {b:.4f}")
    print("       frontier (names tick, D): "+"  ".join(f"({g:.3f},{best(g):.3f})" for g in np.linspace(1/N, gm, 6)[:-1]))

print("  Concrete gentle stamps, whole state simulated (hand marks moved half a tick, operators a+b|m><m|; b=1 is a full reading):")
for N in (2, 4):
    o = []
    for b in (.2, .5, .8, 1.):
        a = (-2*b+np.sqrt(4*b*b+4*N*(1-b*b)))/(2*N); Vh = turn(N, .5); A = np.array([Vh@(a*np.eye(N)+b*np.diag(np.eye(N)[m]))@Vh.conj().T for m in range(N)])
        D = gap([p+(f+.5)/4 for p in range(2) for f in range(4)], [1]*4+[-1]*4, A, sharp(N), [(1., ideal(N)), (2., ideal(N))], 2)
        o.append((np.mean([np.linalg.norm(A[0]@turn(N, f)@sharp(N))**2 for f in (np.arange(8)+.5)/8]), D))
    print(f"    N={N}: "+"  ".join(f"({g:.3f},{d:.3f})" for g, d in o))
for N, M in ((2, 4), (4, 8)):                           # section 3's best stamp (all levels marked) on a watched clock
    A = np.array([np.outer(turn(N, 0)[:, 0]*0+np.exp(2j*np.pi*np.arange(N)*b/N)/np.sqrt(N), np.exp(-2j*np.pi*np.arange(N)*a/N)/np.sqrt(N)) for a in range(N) for b in range(N)])/np.sqrt(N)
    D = gap([0., 1.], [1, -1], A, sharp(N), [(1., ideal(N)), (2., ideal(N))], 2); print(f"  Section 3's style of stamp (levels marked before and after) on a clock watched each tick, N={N}: D={D:.3f} even ON the ticks")

head("(a) Stamps that take time, on a wheel with a lowest energy; time-independent total energy")
def slow(N, tau, Q, phi, ti, tj, look=0, sub=40):
    """Row kick q, |q|<=Q; the coupling lasts tau ticks, centred on ti (ket) or tj (bra). look=1: watched each tick."""
    q = np.arange(-Q, Q+1); R = len(q); k = np.arange(N)
    F = np.exp(2j*np.pi*np.outer(k, k)/N)/np.sqrt(N); H0 = F@np.diag(2*np.pi*k/N)@F.conj().T
    X = np.broadcast_to(np.outer(phi, phi.conj()), (R, R, N, N)).astype(complex).copy(); dt = 1/sub; end = max(ti, tj)+tau/2+1
    pot = 2*np.pi*k/N; cache = {}
    def u(a):
        a = round(a, 9)
        if a not in cache:
            o = []
            for qq in q:
                e, v = np.linalg.eigh(H0+np.diag(a*qq*pot)); o.append((v*np.exp(-1j*e*dt))@v.conj().T)
            cache[a] = np.array(o)
        return cache[a]
    for s in range(int(round(end*sub))):
        on = lambda c: max(0., min((s+1)*dt, c+tau/2)-max(s*dt, c-tau/2))/dt/tau
        X = np.einsum('qab,qpbc->qpac', u(on(ti)), X); X = np.einsum('qpab,pcb->qpac', X, u(on(tj)).conj())
        if look and (s+1) % sub == 0: X = X*np.eye(N)
    return nn(np.einsum('qpaa->qp', X))/R
N = 12
for lk in (0, 1): print(f"  sharp hand, 12 hands, fine row, {'watched every tick' if lk else 'not watched'}: "+"  ".join(f"{tau:g} ticks: {slow(N,tau,5,sharp(N,2),3.,6.,lk):.3f}" for tau in (.05, .5, 1., 2.)))
def packet(N, c, s):
    k = np.arange(N); d = (k-c*N+N/2) % N-N/2; p = np.exp(-d**2/(4*(s*N)**2))*np.exp(2j*np.pi*k*(N//2)/N); return p/np.linalg.norm(p)
print("  smooth hand (width 0.08 turn), row good to about 1/5 turn, stamp lasting 0.1 turn, events 0.2 turn apart:")
print("   "+"  ".join(f"{N} levels: {slow(N,.1*N,2,packet(N,.25,.08),.15*N,.35*N,0,8):.5f}" for N in (6, 8, 12, 16, 24)))

head("(a') A clock watched all the time")
for looks in (1, 2, 4, 16):
    N = 8; p = np.outer(sharp(N), sharp(N)).astype(complex); U = turn(N, 1/looks)
    for _ in range(2*looks): p = (U@p@U.conj().T)*np.eye(N)
    print(f"  8 sharp hands, {looks:2d} looks per tick: chance the hand is right after two ticks {p[2,2].real:.3f}, still at start {p[0,0].real:.3f}")
def kern(N, w, D=None):
    d = np.subtract.outer(np.arange(N), np.arange(N)); d = (d+N/2) % N-N/2; return np.exp(-(d/N)**2/(8*w**2))
def soft(N, r, R=24):
    c = np.arange(R)/R; k = np.arange(N)/N; d = (k[None]-c[:, None]+.5) % 1-.5; a = np.exp(-d**2/(4*r**2)); a /= np.sqrt((a**2).sum(0)); return np.array([np.diag(x) for x in a]).astype(complex)
print("  smooth hand (0.08 turn) watched 64 times a turn, each look good to 0.3 turn (0.04 turn after a full turn); stamp good to 0.08 turn; 8 slots at arbitrary moments:")
for N in (8, 12, 16, 24, 32, 48):
    t = (np.arange(8)*.09+.037)*N; look = [((m+1)*N/64, kern(N, .3)) for m in range(64)]
    ph = packet(N, 0., .08); D = gap(t, [1]*4+[-1]*4, soft(N, .08), ph, look, N)
    p = np.outer(ph, ph.conj())
    for m in range(64): U = turn(N, N/64); p = (U@p@U.conj().T)*kern(N, .3)
    d = (np.arange(N)/N+.5) % 1-.5; print(f"    {N:2d} levels: early/late D={D:.5f}, hand's spread after one turn {np.sqrt((np.diag(p).real*d**2).sum()):.3f} turn")

head("4, 5. Leaked rows, M=8")
for wd in (1, 2, 4, 8):
    o = []
    for z in ([1]*4+[-1]*4, [1, -1]*4):
        p = {s: np.bincount([(i+k) % 8 for i in range(8) if z[i] == s for k in range(wd)], minlength=8)/4/wd for s in (1, -1)}; o.append(np.sqrt(p[1]*p[-1]).sum())
    print(f"  offset over {wd}: early/late {o[0]:.3f}, alternating {o[1]:.3f}")
print("  T-slot price: "+", ".join(f"T={T}: {1-1/T**2-(1-1/T)**2:.4f}={2*(T-1)/T**2:.4f}" for T in (2, 5, 12)))

head("6. Atom in the cavity, 12 bins, full phase pi")
def atom(th, z, n=1):
    S = {1: 0, -1: 0}
    for a, s in zip(th, z):
        v = np.array([1.]);
        for _ in range(n): v = np.kron(v, np.array([1, np.exp(1j*a)])/np.sqrt(2))
        S[s] = S[s]+np.outer(v, v.conj())*2/len(z)
    return fid(S[1], S[-1])
E = [1]*6+[-1]*6; th = np.pi*(np.arange(12)+.5)/12
print("  even coupling: "+", ".join(f"{n} atom(s) {atom(th,E,n):.3f}" for n in (1, 3))+f"; alternating {atom(th,[1,-1]*6):.4f}; two bins only {atom([0,np.pi/2],[1,-1]):.3f}")
def sym(th, n):                                         # n atoms in the symmetric space
    from math import comb
    v = [np.array([np.sqrt(comb(n, m)/2**n)*np.exp(1j*a*m) for m in range(n+1)]) for a in th]
    return fid(sum(np.outer(x, x.conj()) for x in v[:6])/6, sum(np.outer(x, x.conj()) for x in v[6:])/6)
print(f"  ten atoms {sym(th,10):.3f}")
from math import erf
x = np.linspace(-1.5, 1.5, 13); x = (x[1:]+x[:-1])/2; g = np.array([.5*(1-erf(np.sqrt(2)*a)) for a in x])*np.pi   # shift ~ coupling squared, exp(-2z^2/w^2)
print(f"  real Gaussian mode, bins over 3 waists: one atom {atom(g,E):.3f}")
xi = 2*np.pi*.93e-3; print("  Kotler: phase 4*xi*T = %.2f rad (paper: 21.6 degrees), conditional clock phase 8*xi*T = %.2f rad"%(4*xi*15, 8*xi*15))
for a in (.1, 4*xi*15, 8*xi*15): print(f"    total phase {a:.2f}: loss {1-atom(a*(np.arange(12)+.5)/12,E):.5f}")
print(f"\ntotal {time.time()-T0:.0f}s")
