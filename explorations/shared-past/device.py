"""Two receiving contacts, seven coalitions, and what a joint attack costs. See DEVICE.md.
Angles in radians, action = energy x time / hbar. S sector: |0..M-1> one A, |M> quiet."""
import itertools, sys
import numpy as np
from scipy.linalg import expm
from scipy.sparse import kron, identity, csr_matrix, diags
from scipy.sparse.linalg import expm_multiply

rng = np.random.default_rng(254)
Y = np.array([[0, -1j], [1j, 0]])
FAIL = []
def check(name, ok, info=""):
    print(("ok    " if ok else "FAIL  ") + name, info)
    if not ok: FAIL.append(name)
td = lambda a, b: .5*np.abs(np.linalg.eigvalsh(a-b)).sum()
rot = lambda a: np.array([[np.cos(a), -np.sin(a)], [np.sin(a), np.cos(a)]])   # exp(-i a Y)
def zpat(M): return np.r_[np.ones(M//2), -np.ones(M//2)]

# ---------- the hardware ----------
def pointer0(M, th):
    v = np.ones(1)
    for _ in range(M): v = np.kron(v, [np.cos(th), np.sin(th)])
    return v
def contact(psi, M, row, phi):
    """exp(-i phi sum_i (2 n_i - 1) Y_i) on a row; psi has shape (M+1, 2^M, 2^M, ...)."""
    out = psi.copy()
    for s in range(M+1):
        t = np.moveaxis(out[s], row, 0); sh = t.shape
        t = t.reshape((2,)*M + (-1,))
        for i in range(M):
            t = np.moveaxis(np.tensordot(rot(phi if s == i else -phi), t, (1, i)), 0, i)
        out[s] = np.moveaxis(t.reshape(sh), 0, row)
    return out
def written(sig, M, A, B):
    """sig: M+1 amplitudes. A, B = (start angle, phi=J t/hbar)."""
    p = np.einsum('i,j,k->ijk', sig, pointer0(M, A[0]), pointer0(M, B[0])).astype(complex)
    return contact(contact(p, M, 0, A[1]), M, 1, B[1])
def H_row(M, row):
    """Explicit sparse contact Hamiltonian / J, for the independent check."""
    d = 2**M; tot = csr_matrix(((M+1)*d*d,)*2, dtype=complex)
    for i in range(M):
        n = -np.ones(M+1); n[i] = 1
        op = kron(kron(identity(2**i), csr_matrix(Y)), identity(2**(M-1-i)))
        r = kron(op, identity(d)) if row == 0 else kron(identity(d), op)
        tot = tot + kron(diags(n), r)
    return tot.tocsr()
def reduced(psi, keep):
    axes = [k for k in range(3) if k in keep] + [k for k in range(3) if k not in keep]
    n = int(np.prod([psi.shape[k] for k in keep]))
    m = psi.transpose(axes).reshape(n, -1)
    return m @ m.conj().T
def settings(eps, q):
    a, b = np.arccos(np.sqrt(eps)), np.arcsin(np.sqrt(q))
    return (a+b)/2, (a-b)/2                       # start angle, phi

def quiet_formula(M, u):
    lam = (1+(M-1)*u)/M
    return .5*((1-lam) + np.sqrt((1+lam)**2-4*u))
def part12():
    COAL = {'S': (0,), 'A': (1,), 'B': (2,), 'AB': (1, 2), 'SA': (0, 1), 'SB': (0, 2)}
    worst = worstq = 0
    for M, eA, qA, eB, qB in [(2, 1/64, 0, 1/64, 0), (2, .2, .05, .1, .02), (4, 1/64, 0, 1/64, 0),
                              (4, .2, .05, .1, .02), (4, .5, 0, .03, .01), (6, 1/64, 0, .1, .02)]:
        A, B = settings(eA, qA), settings(eB, qB)
        c = np.r_[np.ones(M), 0]/np.sqrt(M); cz = np.r_[zpat(M), 0]/np.sqrt(M); vac = np.eye(M+1)[M]
        P0, P1, Q = (written(s, M, A, B) for s in (c, cz, vac))
        if M <= 4:                                # second method: exponentiate the Hamiltonian
            p = np.einsum('i,j,k->ijk', c, pointer0(M, A[0]), pointer0(M, B[0])).ravel().astype(complex)
            v = expm_multiply(-1j*(A[1]*H_row(M, 0)+B[1]*H_row(M, 1)), p)
            check(f"M={M} Hamiltonian exponential = site rotations", np.linalg.norm(v-P0.ravel()) < 1e-10)
        bc = lambda e, q: np.sqrt((1-q)*e)+np.sqrt(q*(1-e))
        uA, uB = bc(eA, qA)**2, bc(eB, qB)**2
        assert abs(uA-np.cos(2*A[1])**2) < 1e-12
        # named errors, read from the full state
        nm = written(np.eye(M+1)[0], M, A, B)
        pa = (np.abs(nm[0])**2).sum(1).reshape((2,)*M)
        assert abs(pa[0].sum()-eA) < 1e-12 and abs(pa.take(1, axis=1).sum()-qA) < 1e-12
        predx = dict(S=uA*uB, A=0, B=0, AB=0, SA=uB, SB=uA)
        predq = dict(S=1, A=quiet_formula(M, uA), B=quiet_formula(M, uB), AB=quiet_formula(M, uA*uB), SA=1, SB=1)
        row = []
        for k, keep in COAL.items():
            if M == 6 and k in ('AB', 'SA', 'SB'): continue
            r0, r1, rq = (reduced(p, keep) for p in (P0, P1, Q))
            dx, dq = td(r0, r1), td(r0, rq); row.append(f"{k}:{dx:.4f}/{dq:.4f}")
            worst = max(worst, abs(dx-predx[k])); worstq = max(worstq, abs(dq-predq[k]))
        ov = abs(np.vdot(P0, P1)); row.append(f"SAB:{np.sqrt(1-ov**2):.4f}/1")
        print(f"   M={M} eps,q A=({eA:.3f},{qA}) B=({eB:.3f},{qB})  influence/occupation  ", *row)
    check("coalition influence formulas D_R = prod missing cos^2 gamma", worst < 1e-9, f"{worst:.1e}")
    check("occupation formula", worstq < 1e-9, f"{worstq:.1e}")
    # general marks: gap = root fidelity of what is missing, conditioned on sign class
    w = 0
    for _ in range(30):
        M, d = 6, 5; v = rng.normal(size=(M, d))+1j*rng.normal(size=(M, d)); v /= np.linalg.norm(v, axis=1)[:, None]
        g = v.conj() @ v.T; z = zpat(M)
        lhs = td(g/M, np.outer(z, z)*g/M); rhs = 2/M*np.linalg.svd(g[:M//2, M//2:], compute_uv=False).sum()
        w = max(w, abs(lhs-rhs))
    check("D = root fidelity of missing sign-class states, arbitrary marks", w < 1e-10, f"{w:.1e}")

# ---------- the gentle joint attack ----------
def Rstar(M, G): return (1-2/M*(1-np.cos(np.arcsin(G)/2)))**2
h = lambda G: (1-np.sqrt(1-G*G))/2
def gentle(psi, M, chi, A, B, back=True):
    """Unwrite both rows, couple a probe (start pi/4) by exp(-i chi/2 (P0-P1) Y), rewrite."""
    p = contact(contact(psi, M, 0, -A[1]), M, 1, -B[1])
    c = np.r_[np.ones(M), 0]/np.sqrt(M); cz = np.r_[zpat(M), 0]/np.sqrt(M)
    P0, P1 = np.outer(c, c), np.outer(cz, cz); r = np.eye(M+1)-P0-P1
    pr = np.array([1, 1])/np.sqrt(2)
    U = [np.einsum('ab,k->akb', X, rot(s*chi/2) @ pr) for X, s in ((P0, 1), (P1, -1), (r, 0))]
    q = np.einsum('akb,bij->aijk', sum(U), p)
    return contact(contact(q, M, 0, A[1]), M, 1, B[1])
def part3():
    A = B = settings(1/64, 0); eps = 1/64; w = wr = 0
    for M in (2, 4, 6):
        z = zpat(M)
        for G in (.3, .8, 1.):
            chi = np.arcsin(G); outs = []
            for s in (np.r_[np.ones(M), 0], np.r_[z, 0]):
                f = gentle(written(s/np.sqrt(M), M, A, B), M, chi, A, B)
                outs.append((np.abs(f[..., 1])**2).sum())
            hit = addr = 0
            for i in range(M):
                f = np.abs(gentle(written(np.eye(M+1)[i], M, A, B), M, chi, A, B))**2
                addr += f[i].sum()/M
                hit += np.take(f.sum((0, 2, 3)).reshape((2,)*M), 1, axis=i).sum()/M
            w = max(w, abs(outs[0]-outs[1]-G)); wr = max(wr, abs(addr-Rstar(M, G)), abs(hit-Rstar(M, G)*(1-eps)))
            print(f"   gentle M={M} G={outs[0]-outs[1]:.3f} address kept={addr:.4f}, Alice's own latch hit={hit:.4f} (before {1-eps:.4f})")
    check("gentle attack gap", w < 1e-10); check("handled latch and address = R*(M,G)", wr < 1e-10)
    # hostile search: monotone ascent over all instruments (4 outcomes, any Kraus maps)
    best = -9
    for M in (2, 4, 8):
        c, z = np.ones(M)/np.sqrt(M), zpat(M)/np.sqrt(M); D = np.outer(c, c)-np.outer(z, z)
        for lam in (.02/M, .1/M, .3/M, 1/M, 3/M):
            for _ in range(5):
                n = 4; sg = np.array([1, 1, -1, -1])
                V = np.linalg.qr(rng.normal(size=(n*M, M))+1j*rng.normal(size=(n*M, M)))[0].reshape(n, M, M)
                for _ in range(1500):
                    g = np.zeros_like(V)
                    for m in range(n):
                        g[m] = np.diag(np.diag(V[m]))/M + lam/2*sg[m]*V[m] @ D + V[m]*lam
                    a, _, b = np.linalg.svd(g.reshape(n*M, M), full_matrices=False); V = (a @ b).reshape(n, M, M)
                R = sum((np.abs(np.diag(k))**2).sum() for k in V)/M
                G = sum(s/2*np.real(np.trace(k @ D @ k.conj().T)) for s, k in zip(sg, V))
                best = max(best, R-Rstar(M, min(1, abs(G))))
    check("75 searches over instruments: none beats R*", best < 1e-6, f"best excess {best:.1e}")
    print("   smallest even M with address damage at G=1 below 1/64:", next(M for M in range(2, 999, 2) if 1-Rstar(M, 1) < 1/64))
    # what the probe contact must cost, and a touch of the untouched row
    def F(M, u): return (M-2)*(1-u)/M+2*np.sqrt(((1-u)/M+u)*(1-u)/M)
    for M in (4, 64):
        print(f"   M={M}: probe action >= {np.pi/4:.4f} at G=1; action touching a 1/64 row >= "
              f"{.5*(np.pi/2-np.arccos(F(M, 1/64))):.4f}")

# ---------- local attacks with messages ----------
def part_local():
    # (a) pair-swap parity on S, A and B separately, multiply the three signs
    for M in (2, 4):
        A = B = settings(1/64, 0); perm = np.r_[np.arange(M//2, M), np.arange(M//2)]
        bits = np.array(list(itertools.product((0, 1), repeat=M))); w = 1 << np.arange(M)[::-1]
        rowp = bits[:, perm] @ w; sp = np.r_[perm, M]
        def measure(psi):
            for a, b, c in itertools.product((1, -1), repeat=3):
                f = (psi+a*psi[sp])/2; f = (f+b*f[:, rowp])/2; f = (f+c*f[:, :, rowp])/2
                yield a*b*c, f
        par = [sum(s*(np.abs(f)**2).sum() for s, f in measure(written(np.r_[v, 0]/np.sqrt(M), M, A, B)))
               for v in (np.ones(M), zpat(M))]
        g = written(np.eye(M+1)[0], M, A, B); hit = lit = 0
        for s, f in measure(g):
            pa = (np.abs(f)**2).sum((0, 2)); hit += pa[bits[:, 0] == 1].sum(); lit += pa[1:].sum()
        check(f"M={M} local swap parity: G=1, own latch halves, row OR unchanged",
              abs(par[0]-1) < 1e-10 and abs(par[1]+1) < 1e-10 and abs(hit-.5*63/64) < 1e-10 and abs(lit-63/64) < 1e-10,
              f"latch {hit:.4f} OR {lit:.4f}")
    # (b) rows measured first, S last: G <= 2 sqrt(e(1-e)), e = which-sign-class error of the row
    worst = -9
    for _ in range(2000):
        M = 8; al = rng.normal(size=M)*np.exp(rng.normal()*rng.normal(size=M)); p = al**2/sum(al**2); z = zpat(M)
        e = min(p[z > 0].sum(), p[z < 0].sum()); psi = al/np.linalg.norm(al)
        worst = max(worst, np.sqrt(max(0, 1-abs(psi @ (z*psi))**2))-2*np.sqrt(e*(1-e)))
    check("S-last local bound is met with equality for rank-one row readings", abs(worst) < 1e-7)
    # rows with overlapping records still have an equal-modulus reading, so rows can be measured first with no loss
    M = 8; g = (1-1/64)*np.eye(M)+1/64; ev, W = np.linalg.eigh(g); b = W @ np.diag(np.sqrt(ev)) @ W.T
    f = np.exp(2j*np.pi*np.outer(np.arange(M), np.arange(M))/M)/np.sqrt(M); a = np.abs(f @ b)
    check("Fourier reading of a row is flat in the address", np.ptp(a, axis=1).max() < 1e-12)
    # (c) slightly tilted reading of every latch, no quantum link: pays in false alarms over the bank
    for M in (64, 1024, 16384):
        for k in (.3, 1, 3):
            d = k/np.sqrt(M); Gs = []
            for _ in range(1000):
                i = rng.integers(M); odds = np.zeros(M)
                for _r in range(2):
                    s = rng.random(M) < d; s[i] = rng.random() < 1-d
                    odds += np.where(s, 1, -1)*np.log((1-d)/d)
                p = np.exp(odds-odds.max()); p /= p.sum(); Gs.append(np.sqrt(max(0, 1-(p @ zpat(M))**2)))
            print(f"   tilted latches both rows M={M} per-latch error {d:.4f}: G={np.mean(Gs):.3f}"
                  f"  quiet row silent={(1-d)**M:.3f}; if unknown flips on both rows, G={(4*d*(1-d))**2:.1e}")

# ---------- unnoticed record, clock exhaust, budgets, benchmark ----------
def part45():
    M = 16
    for name, z in (("halves", zpat(M)), ("alternating", (-1.)**np.arange(M))):
        r = []
        for s in (0, .05, .2, 1, 3):
            g = np.exp(-s*s*np.subtract.outer(np.arange(M), np.arange(M))**2/2)
            r.append(f"{s}:{td(g/M, np.outer(z, z)*g/M):.3f}")
        print(f"   slot-dependent stop time, sigma_E*dt/hbar : SAB gap ({name}) ", *r)
    g = np.arccos(1/8)
    print(f"   write action per slot at eps=1/64: {g/2:.4f} per row; pair total {g:.4f}; one perfect row needs {np.pi/4:.4f}")
    for M in (4, 64):
        L = np.log2(M)
        print(f"   M={M} summed-norm action: write both rows {M*g:.1f}, unwrite+rewrite both {2*M*g:.1f}, collective probe {M*np.pi/8:.1f}, "
              f"reusable phase gate {M*np.pi/4:.1f}; rows apart: {4*L:.0f} ebits, {8*L:.0f} bits")
    print("   F20 benchmark, q=0 eps=1/64: row OR packet-minus-quiet = %.6f >= 31/32 = %.6f" % (63/64, 31/32))
    for M in (4, 64):
        q = 1/64; hitq = 1-(1-q)**M; hitp = 1-1/64*(1-q)**(M-1)
        print(f"   same 1/64 meant PER POINTER with q=1/64, M={M}: OR gap {hitp-hitq:.4f}")

part12(); part3(); part_local(); part45()
print("FAILED:" if FAIL else "all checks passed", *FAIL); sys.exit(bool(FAIL))
