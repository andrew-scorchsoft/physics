#!/usr/bin/env python3
"""Independent test of FREEZE2.md (P58).  Written from GAME.md, FREEZE2.md, THEOREM.md
(setting and statement), Theorem 5 of TRADEOFF-BLIND.md and, for the unfrozen extra,
Protocol 1 of MESSAGES.md.  Imports nothing else in this folder.  Seed 20261229.

  python3 holdout2.py            all parts on 4 processes, written to holdout2.txt
  python3 holdout2.py part2      one part, to the screen

Reduction used in items 1 and 3 (perfect rows).  E_{q;a,b} is the effect "guess q, audits read
a and b".  Three finite groups of LOCAL unitaries leave both averaged states and all scores alone:
  (i)  X^a on Alice with her audit value moved by a, and the same for Bob.  The secret shifts are
       uniform, so the averaged states are invariant.
  (ii) Z_S^-1 Z_A and Z_S^-1 Z_B.  Each shifted packet is an eigenvector: |i>|i+g> gets the phase
       w^g for every i.  Audits are diagonal, so they do not move.
Averaging over them keeps an instrument complete and separable (or PPT).  So one may take
E_{q;a,b} = X^a X^b F_q (...)^+, with F_q block diagonal: blocks F_q[g,h]_{ij} joining
|i,i+g,i+h> to |j,j+g,j+h>.  Completeness is sum_{q,g,h} F_q[g,h] = 1_M.  A partial transpose only
moves entry (i,j) to another block, so every cone is M x M.  No approximation is made.
"""
import sys, os, time, io
os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np, scipy.sparse as sp
from itertools import product, permutations
from scipy.optimize import linprog, minimize, brentq
import cvxpy as cp
SEED = 20261229
phi = lambda d: 4*d*(1-d)
pos = lambda H: ((lambda w, V: (V*np.clip(w, 0, None)) @ V.conj().T)(*np.linalg.eigh((H+H.conj().T)/2)))

def kron(*a):
    r = a[0]
    for b in a[1:]: r = np.kron(r, b)
    return r

def states(c, M, rows=None):
    """All shifted packets as an array [g,h] -> vector on S,A,B.  rows[l] = pointer state l."""
    R = np.eye(M) if rows is None else rows
    I = np.eye(M)
    return np.array([[sum(c[i]*kron(I[i], R[(i+g) % M], R[(i+h) % M]) for i in range(M))
                      for h in range(M)] for g in range(M)])

# ---------------------------------------------------------------- reduced PPT programme
def ppt_reduced(c0, c1, dA, dB, cx=False, ppt=True):
    """max G over PPT instruments, both audits right with prob >= 1-d on named runs (address law
    averaged over x: the most permissive reading).  Returns primal value and repaired dual bound."""
    M = len(c0); p = (abs(c0)**2+abs(c1)**2)/2
    Delta = np.outer(c1, c1.conj())-np.outer(c0, c0.conj())
    pairs = [(i, j) for i in range(M) for j in range(i, M)]
    pid = {q: k for k, q in enumerate(pairs)}; npair = len(pairs)
    nb = 2*M*M; nre = nb*npair; n = nre*(2 if cx else 1)
    x = cp.Variable(n)
    blk = lambda q, g, h: q*M*M+(g % M)*M+(h % M)
    maps = {"id": lambda q, u, v, i, j: blk(q, u, v)}
    if ppt:
        maps["A"] = lambda q, u, v, i, j: blk(q, u-i-j, v)
        maps["B"] = lambda q, u, v, i, j: blk(q, u, v-i-j)
        maps["S"] = lambda q, u, v, i, j: blk(q, u-i-j, v-i-j)
    d = 2*M if cx else M
    cons, info = [], []
    for name, f in maps.items():
        for q, u, v in product(range(2), range(M), range(M)):
            r, cc, val = [], [], []
            def put(a, b, col, s): r.append(a+d*b); cc.append(col); val.append(s)
            for i in range(M):
                for j in range(M):
                    lo, hi = min(i, j), max(i, j); k = f(q, u, v, i, j)*npair+pid[lo, hi]
                    put(i, j, k, 1.)
                    if cx:
                        put(i+M, j+M, k, 1.)
                        if i != j:
                            s = 1. if i < j else -1.
                            put(i, j+M, k+nre, -s); put(i+M, j, k+nre, s)
            Pm = sp.csr_matrix((val, (r, cc)), shape=(d*d, n))
            X = cp.reshape(Pm @ x, (d, d), order="F")
            cons.append(X >> 0); info.append((name, q, u, v))
    ncone = len(cons)
    # completeness
    r, cc, val, rhs = [], [], [], []
    for k, (i, j) in enumerate(pairs):
        for b in range(nb): r.append(k); cc.append(b*npair+k); val.append(1.)
        rhs.append(float(i == j))
    if cx:
        kk = npair
        for k, (i, j) in enumerate(pairs):
            if i == j: continue
            for b in range(nb): r.append(kk); cc.append(nre+b*npair+k); val.append(1.)
            rhs.append(0.); kk += 1
        for k, (i, j) in enumerate(pairs):
            if i == j:
                for b in range(nb): r.append(kk); cc.append(nre+b*npair+k); val.append(1.)
                rhs.append(0.); kk += 1
    A = sp.csr_matrix((val, (r, cc)), shape=(max(r)+1, n))
    cons.append(A @ x == np.array(rhs))
    obj = np.zeros(n); ca = np.zeros(n); cb = np.zeros(n)
    for g, h in product(range(M), range(M)):
        for k, (i, j) in enumerate(pairs):
            f = 1. if i == j else 2.
            z = Delta[i, j]            # Re tr(F Delta) = sum Re F Re D + Im F Im D
            obj[blk(1, g, h)*npair+k] = f*z.real
            if cx and i != j: obj[nre+blk(1, g, h)*npair+k] = f*z.imag
        for q in range(2):
            ia, ib = (-g) % M, (-h) % M
            ca[blk(q, g, h)*npair+pid[ia, ia]] += p[ia]; cb[blk(q, g, h)*npair+pid[ib, ib]] += p[ib]
    cons += [ca @ x >= 1-dA, cb @ x >= 1-dB]
    pr = cp.Problem(cp.Maximize(obj @ x), cons); pr.solve(**(dict(solver=cp.SCS, eps_abs=1e-5, eps_rel=1e-5) if cx else dict(solver=cp.CLARABEL)))
    # --- repaired dual: any Z >= 0, lam >= 0, Y with Y - C_b >= 0 for every block b
    C = np.zeros((nb, M, M), complex)
    for g, h in product(range(M), range(M)):
        C[blk(1, g, h)] += Delta
    lam = [max(0., float(cons[-2].dual_value)), max(0., float(cons[-1].dual_value))]
    for g, h in product(range(M), range(M)):
        for q in range(2):
            C[blk(q, g, h)][(-g) % M, (-g) % M] += lam[0]*p[(-g) % M]
            C[blk(q, g, h)][(-h) % M, (-h) % M] += lam[1]*p[(-h) % M]
    for t in range(ncone):
        name, q, u, v = info[t]
        if name == "id": continue
        Z = cons[t].dual_value; Z = (Z+Z.T)/2
        Zc = (Z[:M, :M]+Z[M:, M:]+1j*(Z[M:, :M]-Z[:M, M:])) if cx else Z.astype(complex)
        Zc = pos(Zc)
        for i, j in product(range(M), range(M)): C[maps[name](q, u, v, i, j)][i, j] += Zc[i, j]
    y = cons[ncone].dual_value; best = np.inf
    for sgn in (1, -1):
        Y = np.zeros((M, M), complex)
        for k, (i, j) in enumerate(pairs):
            if i == j: Y[i, i] = sgn*y[k]
            else: Y[i, j] += sgn*y[k]/2; Y[j, i] += sgn*y[k]/2
        if cx:
            kk = npair
            for (i, j) in pairs:
                if i == j: continue
                Y[i, j] += 1j*sgn*y[kk]/2; Y[j, i] -= 1j*sgn*y[kk]/2; kk += 1
        eps = max(0., max(np.linalg.eigvalsh(Ci-Y)[-1] for Ci in C))+1e-12
        best = min(best, np.trace(Y).real+M*eps-lam[0]*(1-dA)-lam[1]*(1-dB))
    return pr.value, best

def ppt_full_M2(d):
    """No symmetry reduction at all, M=2: eight free 8x8 effects."""
    M = 2; z = [np.ones(2)/2**.5, np.array([1, -1])/2**.5]
    rho = [sum(np.outer(v, v) for v in states(c, M).reshape(-1, 8))/4 for c in z]
    E = {k: cp.Variable((8, 8), hermitian=True) for k in product(range(2), repeat=3)}
    cons = [sum(E.values()) == np.eye(8)]
    for e in E.values():
        cons += [e >> 0]+[cp.partial_transpose(e, (2, 2, 2), ax) >> 0 for ax in range(3)]
    I = np.eye(2)
    for row in (0, 1):
        ok = 0
        for (q, a, b), e in E.items():
            P = np.outer(I[(a, b)[row]], I[(a, b)[row]])
            ok = ok+cp.real(cp.trace(e @ (kron(I, P, I) if row == 0 else kron(I, I, P))))/8
        cons.append(ok >= 1-d)
    G = cp.real(sum(cp.trace(E[1, a, b] @ (rho[1]-rho[0])) for a in range(2) for b in range(2)))
    pr = cp.Problem(cp.Maximize(G), cons); pr.solve(solver=cp.CLARABEL); return pr.value

# ---------------------------------------------------------------- item 1
def part1(out):
    M = 6; d = .1; X = np.roll(np.eye(M), 1, 0); I = np.eye(M)
    print("ITEM 1. M=6, shifts on every run, average error 0.1 per row. Frozen: 0.360 +- 0.002", file=out)
    a = ppt_full_M2(.1); b, bd = ppt_reduced(np.ones(2)/2**.5, np.array([1, -1])/2**.5, .1, .1)
    print(f"  reduction check, M=2: PPT without any reduction {a:.6f}, reduced {b:.6f}", file=out)
    for z in ([1, 1, 1, -1, -1, -1], [1, -1, 1, -1, 1, -1]):
        z = np.array(z); c0 = np.ones(M)/M**.5; c1 = z/M**.5
        v, u = ppt_reduced(c0, c1, d, d)
        j, ju = ppt_reduced(c0, c1, d, d, ppt=False)
        s = lambda t: "".join("+-"[int(k < 0)] for k in t)
        print(f"  z={s(z)}: PPT primal {v:.6f}, repaired dual {u:.7f}; joint quantum (no PPT) {j:.4f}", file=out)
        # explicit LOCC protocol, Kraus by Kraus, every shift
        th = np.arcsin(d**.5); Sw = np.linalg.matrix_power(X, 3)
        KA = [(np.cos(th)*I+s_*np.sin(th)*Sw)/2**.5 for s_ in (1, -1)]
        KS = [(I+s_*Sw)/2 for s_ in (1, -1)]
        comp = max(abs(sum(k.T@k for k in KA)-I).max(), abs(sum(k.T@k for k in KS)-I).max())
        P = np.zeros((2, 2)); worst = 0
        for x, c in enumerate((c0, c1)):
            V = states(c, M)
            for g, h in product(range(M), range(M)):
                T = V[g, h].reshape(M, M, M)
                pg = np.zeros(2)
                for (is_, ks), (ia, ka), (ib, kb) in product(enumerate(KS), enumerate(KA), enumerate(KA)):
                    pg[(is_+ia+ib) % 2] += np.sum(np.einsum("ai,bj,ck,ijk->abc", ks, ka, kb, T)**2)
                P[x] += pg/M**2
        eA = max(1-sum(k[l, l]**2 for k in KA) for l in range(M))
        # audit by simulation on every named configuration
        err = np.zeros((M, M, M, 2))
        for i, a_, b_ in product(range(M), repeat=3):
            for ks, ka, kb in product(KS, KA, KA):
                w = np.sum(ks[:, i]**2); pa, pb = ka[:, a_]**2, kb[:, b_]**2
                err[i, a_, b_] += [w*(pa.sum()-pa[a_])*pb.sum(), w*pa.sum()*(pb.sum()-pb[b_])]
        print(f"     LOCC swap protocol: G={P[1,1]-P[0,1]:.6f}, errors mean {err.mean((0,1,2)).round(6)}, "
              f"worst {err.max():.6f}, completeness {comp:.1e}", file=out)

# ---------------------------------------------------------------- item 2
def thm5(M, G):
    u = (1+G)**.5+(1-G)**.5; z = np.array([1]*(M//2)+[-1]*(M//2))
    chi = [np.ones(M)/M**.5, z/M**.5]; R = np.eye(M)-sum(np.outer(c, c) for c in chi)
    w = [[(1+G)**.5, (1-G)**.5], [(1-G)**.5, (1+G)**.5]]
    psi = np.array([[(R[k]+sum(w[g][x]*chi[x]*chi[x][k] for x in (0, 1)))/2**.5 for k in range(M)] for g in (0, 1)])
    return psi, chi

def part2(out):
    M = 6
    law = lambda G: ((1+G)**.5-(1-G)**.5)/M*(1+(M-3)*(2-(1+G)**.5-(1-G)**.5)/M)
    G = brentq(lambda g: law(g)-.1, .01, .99); psi, chi = thm5(M, G)
    print("ITEM 2. M=6, shifts on calibration runs only, worst-case error 0.1. Frozen: at least 0.55; fails below 0.5", file=out)
    w3 = np.exp(2j*np.pi/3); ph = np.array([(1,)+t for t in product((1, w3, w3**2), repeat=M-1)])
    Four = np.exp(2j*np.pi*np.outer(range(M), range(M))/M)/M**.5   # column f = Fourier vector
    # every Kraus operator is <f|_S (x) |k><a|D_f (x) |k><b| (written k in both rows)
    eff = np.zeros((2, M, M*M, M*M), complex)
    for g, k in product((0, 1), range(M)):
        r = abs(psi[g, k])**.5; a = np.sign(psi[g, k])*r*ph; b = r*ph.conj()
        v = np.einsum("ni,nj->nij", a, b).reshape(len(ph), -1)
        eff[g, k] = v.T @ v.conj()/len(ph)
    S = eff.sum((0, 1)); rem = np.eye(M*M)-S; dg = np.diag(rem).real
    print(f"  remainder: largest off-diagonal {abs(rem-np.diag(np.diag(rem))).max():.1e}, smallest diagonal {dg.min()+0.:.4f}, "
          f"largest on equal labels {max(abs(dg[i*(M+1)]) for i in range(M)):.1e}", file=out)
    full = np.zeros((M**3, M**3), complex); P = np.zeros((2, 3)); err = np.zeros((M, M, M, 2)); tot = np.zeros((M, M, M))
    r = np.clip(dg, 0, None)
    for f in range(M):
        F = Four[:, f]; Df = np.kron(np.exp(2j*np.pi*f*np.arange(M)/M), np.ones(M))  # A undoes S's phase
        PS = np.outer(F, F.conj())
        for g, k in product((0, 1), range(M)):
            e = Df.conj()[:, None]*eff[g, k]*Df[None, :]
            e = np.outer(Df, Df.conj()).conj()*eff[g, k]
            op = np.kron(PS, e); full += op
            for x in (0, 1):
                v = sum(chi[x][i]*np.eye(M**3)[i*(M*M+M+1)] for i in range(M)); P[x, g] += (v @ op @ v).real
            dd = np.diag(op).real.reshape(M, M, M); tot += dd
            wrong = (np.arange(M) != k)
            err[..., 0] += dd*wrong[None, :, None]; err[..., 1] += dd*wrong[None, None, :]
        op = np.kron(PS, np.diag(r)); full += op; tot += np.diag(op).real.reshape(M, M, M)
        for x in (0, 1):
            v = sum(chi[x][i]*np.eye(M**3)[i*(M*M+M+1)] for i in range(M)); P[x, 2] += (v @ op @ v).real
    print(f"  completeness on all 216 dimensions {abs(full-np.eye(M**3)).max():.1e}; probabilities sum to 1 on all "
          f"216 configurations within {abs(tot-1).max():.1e}", file=out)
    eq = max(err[i, l, l].max() for i in range(M) for l in range(M))
    print(f"  G={P[1,1]-P[0,1]:.6f} (requested {G:.6f}); worst error over configurations {err.max():.6f}, on equal labels {eq:.6f}, "
          f"mean {err.mean():.6f}", file=out)
    # same instrument when shifts are also on influence runs
    Pm = np.zeros(2)
    for x in (0, 1):
        for v in states(chi[x], M).reshape(-1, M**3):
            for f in range(M):
                Df = np.kron(np.exp(2j*np.pi*f*np.arange(M)/M), np.ones(M)); t = Four[:, f].conj() @ v.reshape(M, -1)*Df
                Pm[x] += np.einsum("i,kij,j->", t.conj(), eff[1], t).real/M**2
    print(f"  the same instrument with shifts on influence runs too: G={Pm[1]-Pm[0]:.6f}", file=out)

# ---------------------------------------------------------------- item 3: separable search
def toep(al):   # al: (n,M) -> sum_g al_{i+g} conj al_{j+g}
    M = al.shape[1]; idx = (np.arange(M)[:, None]+np.arange(M)) % M
    Q = al[:, idx]; return np.einsum("nig,njg->nij", Q, Q.conj())

def colgen(c0, c1, d, rng, rounds=80, n=120):
    """Search over ALL separable instruments up to the exact local averaging above.  Columns are
    product effects s,al,be; the LP mixes them with exact completeness; new columns by see-saw."""
    M = len(c0); p = (abs(c0)**2+abs(c1)**2)/2; De = np.outer(c1, c1.conj())-np.outer(c0, c0.conj())
    iu = np.triu_indices(M, 1); I = np.eye(M, dtype=complex)
    S = np.r_[I, I]; A = np.tile(I[0], (2*M, 1)); B = A.copy(); q = np.arange(2*M)//M   # start: read everything, G=D_rec
    def cols(S, A, B, q):
        T = np.einsum("ni,nj->nij", S, S.conj())*toep(A)*toep(B)
        E = np.concatenate([np.einsum("nii->ni", T).real, T[:, iu[0], iu[1]].real, T[:, iu[0], iu[1]].imag], 1).T
        w = abs(S)**2 @ p; na, nb = (abs(A)**2).sum(1), (abs(B)**2).sum(1)
        return E, q*np.einsum("nij,ji->n", T, De).real, w*nb*abs(A[:, 0])**2, w*na*abs(B[:, 0])**2
    rhs = np.r_[np.ones(M), np.zeros(M*(M-1))]; last = -1; stall = 0
    idx = (np.arange(M)[:, None]+np.arange(M)) % M
    for it in range(rounds):
        E, g, ka, kb = cols(S, A, B, q)
        # slack on the off-diagonal rows at price 0.6 keeps the dual tame; the last solve has no slack
        fin = stall >= 14 or it == rounds-1; ns = 0 if fin else M*(M-1); Sl = np.vstack([np.zeros((M, ns)), np.eye(M*(M-1), ns)])
        r = linprog(np.r_[-g, np.full(2*ns, .6)], A_ub=-np.vstack([np.r_[k_, np.zeros(2*ns)] for k_ in (ka, kb)]), b_ub=[d-1, d-1],
                    A_eq=np.hstack([E, Sl, -Sl]), b_eq=rhs, method="highs"); r.x = r.x[:len(g)]
        val = -r.fun; y = -r.eqlin.marginals; lA, lB = -r.ineqlin.marginals
        keep = r.x > 1e-12
        rc = g+lA*ka+lB*kb-y @ E; hold = keep.copy(); hold[np.argsort(-rc)[:2500]] = True
        stall = stall+1 if val < last+1e-6 else 0; last = val
        if os.environ.get("DBG"): print(it, val, len(g), fin)
        if fin: break
        nd = M*(M-1)//2; Y = np.diag(y[:M]).astype(complex)
        Y[iu] = (y[M:M+nd]+1j*y[M+nd:])/2; Y[iu[1], iu[0]] = Y[iu].conj()
        s = rng.normal(size=(n, M))+1j*rng.normal(size=(n, M)); a = rng.normal(size=(n, M))+1j*rng.normal(size=(n, M))
        b = rng.normal(size=(n, M))+1j*rng.normal(size=(n, M)); qq = np.arange(n) % 2
        a[:n//2, 0] += 5; b[:n//2, 0] += 5
        ks = np.flatnonzero(keep)[:n//4]; m = len(ks); sg = 10.**rng.uniform(-3, 0)
        s[:m] = S[ks]+sg*s[:m]; a[:m] = A[ks]+sg*a[:m]; b[:m] = B[ks]+sg*b[:m]; qq[:m] = q[ks]
        nm = lambda v: v/np.linalg.norm(v, axis=1, keepdims=True)
        s, a, b = nm(s), nm(a), nm(b); W = qq[:, None, None]*De-Y     # Re sum_ij T_ij W_ji
        for sweep in range(40):
            H = np.conj(toep(a)*toep(b))*W                            # s^+ H s, H_ji = T~_ij W_ji
            H = np.swapaxes(toep(a)*toep(b), 1, 2)*W
            H = H+np.einsum("n,ij->nij", lA*abs(a[:, 0])**2+lB*abs(b[:, 0])**2, np.diag(p)); ev, V = np.linalg.eigh(H); s = V[:, :, -1]
            for who in (0, 1):
                o = b if who == 0 else a; lo, ls = (lB, lA) if who == 0 else (lA, lB)
                C = np.einsum("ni,nj->nij", s, s.conj())*toep(o); C = np.swapaxes(C, 1, 2)*W   # C_ji multiplies a_{i+g}conj a_{j+g}
                H = np.zeros_like(C)
                for gg in range(M):
                    pr = (np.arange(M)-gg) % M; H += C[:, pr][:, :, pr]
                w = abs(s)**2 @ p
                H = H+np.einsum("n,ij->nij", w*lo*abs(o[:, 0])**2, I); H[:, 0, 0] += w*ls
                ev, V = np.linalg.eigh(H)
                if who == 0: a = V[:, :, -1]
                else: b = V[:, :, -1]
        good = ev[:, -1] > 1e-9
        # partners with S phases Z^k, so that off-diagonal parts can cancel exactly; best guess for each
        s, a, b = s[good], a[good], b[good]
        s = np.concatenate([s*np.exp(2j*np.pi*k*np.arange(M)/M) for k in range(M)]); a = np.tile(a, (M, 1)); b = np.tile(b, (M, 1))
        qn = (cols(s, a, b, np.ones(len(s)))[1] > 0).astype(int)
        S = np.r_[S[hold], s]; A = np.r_[A[hold], a]
        B = np.r_[B[hold], b]; q = np.r_[q[hold], qn]
    x = r.x[keep]
    return val, (x, S[keep], A[keep], B[keep], q[keep]), max(0, ev[:, -1].max())

def fullcheck(ins, c0, c1):
    """Undo the reduction: write every product effect with every shift and phase on C^M(x)3."""
    x, S, A, B, q = ins; M = len(c0); w = np.exp(2j*np.pi/M); al = np.arange(M)
    Tot = np.zeros((M**3,)*2, complex); G1 = Tot.copy(); ok = np.zeros(2); p = (abs(c0)**2+abs(c1)**2)/2
    for wt, s, a, b, qq in zip(x, S, A, B, q):
        for ga, gb in product(range(M), repeat=2):
            vs = []
            for u, v in product(range(M), repeat=2):   # Z_S^-(u+v) Z_A^u Z_B^v, then shifts
                vs.append(kron(s*w**(-(u+v)*al), np.roll(a*w**(u*al), ga), np.roll(b*w**(v*al), gb)))
            vs = np.array(vs)*(wt)**.5/M; e = vs.T @ vs.conj(); Tot += e
            if qq: G1 += e
            dd = np.diag(e).real.reshape((M,)*3); ok += [p @ dd[:, ga, :].sum(1)/M**2, p @ dd[:, :, gb].sum(1)/M**2]
    f = lambda c: np.mean([(v.conj() @ G1 @ v).real for v in states(c, M).reshape(-1, M**3)])
    return abs(Tot-np.eye(M**3)).max(), f(c1)-f(c0), 1-ok

# ---------------------------------------------------------------- items 3 and 4: message protocols
def locc(c0, c1, d, rng, starts=3, r=None, iters=250):
    """S (2 outcomes) -> Alice (2) -> Bob (2) -> Alice again (2) -> S measures optimally; each step may
    depend on everything announced.  Row steps are shift-covariant Kraus operators (diagonal in the
    Fourier basis), so they are complete by construction.  r = Fourier weights of imperfect rows."""
    M = len(c0); r = np.ones(M) if r is None else r; p = (abs(c0)**2+abs(c1)**2)/2
    r0, r1 = np.outer(c0, c0.conj()), np.outer(c1, c1.conj()); De = r1-r0
    F = np.exp(2j*np.pi*(np.subtract.outer(np.arange(M), np.arange(M))[..., None]*np.arange(M))/M)/M
    nS = 2*M*M; n = nS+M*(2+4+8); cs = lambda t: np.stack([np.cos(t), np.sin(t)], -1)
    def ev(X):
        X = np.atleast_2d(X); N = len(X)
        K = (X[:, :M*M]+1j*X[:, M*M:nS]).reshape(N, M, M); U, sv, Vh = np.linalg.svd(K)
        t = np.pi/2*sv**2/(1+sv**2); V = np.swapaxes(Vh.conj(), 1, 2)
        k = nS; a1 = cs(X[:, k:k+2*M].reshape(N, 2, M)); k += 2*M
        b1 = cs(X[:, k:k+4*M].reshape(N, 2, 2, M)); k += 4*M; a2 = cs(X[:, k:].reshape(N, 2, 2, 2, M))
        ka = abs(np.einsum("nsma,nsabmc->nsabcm", a1, a2)); kb = abs(np.einsum("nsamb->nsabm", b1))[:, :, :, :, None, :].repeat(2, 4)
        qa, qb = (ka*r)**2, (kb*r)**2
        Ta, Tb = np.einsum("...m,ijm->...ij", qa, F), np.einsum("...m,ijm->...ij", qb, F)
        L = np.stack([(V*np.cos(t)[:, None, :]) @ Vh, (V*np.sin(t)[:, None, :]) @ Vh], 1)[:, :, None, None, None]
        H = L @ (De*Ta*Tb) @ L; G = np.clip(np.linalg.eigvalsh(H), 0, None).sum((-1, 1, 2, 3, 4))
        wS = np.einsum("nsabcij,j->ns", abs(L)**2, p)[:, :, None, None, None]
        al, be = qa.mean(-1), qb.mean(-1)
        eA = 1-(wS*be*(ka*r).mean(-1)**2).sum((1, 2, 3, 4)); eB = 1-(wS*al*(kb*r).mean(-1)**2).sum((1, 2, 3, 4))
        return G, eA, eB
    def f(x):
        h = 1e-6; X = np.vstack([x, x+h*np.eye(n)]); G, a, b = ev(X)
        v = -G+300*np.clip(a-d, 0, None)**2+300*np.clip(b-d, 0, None)**2+2*(np.clip(a-d, 0, None)+np.clip(b-d, 0, None))
        return v[0], (v[1:]-v[0])/h
    best = 0
    for s in range(starts):
        x = rng.normal(size=n)*.3; x[nS:] = np.pi/4+rng.normal(size=n-nS)*[.1, .3, .6][s % 3]
        x = minimize(f, x, jac=True, method="L-BFGS-B", options=dict(maxiter=iters)).x
        def sh(t): y = x.copy(); y[nS:] = np.pi/4+t*(y[nS:]-np.pi/4); return y
        lo, hi = 0., 1.
        if max(ev(sh(1.))[1:])[0] <= d: lo = 1.
        else:
            for _ in range(40):
                m = (lo+hi)/2
                if max(ev(sh(m))[1:])[0] <= d: lo = m
                else: hi = m
        best = max(best, ev(sh(lo))[0][0])
    return best

def pairs3():
    rng = np.random.default_rng(SEED); M = 6; L = []
    for k in range(10):
        c = rng.normal(size=(2, M))+1j*rng.normal(size=(2, M)); c /= np.linalg.norm(c, axis=1, keepdims=True); L.append(("frozen", c))
    for k in range(4):      # harder, not frozen: same uneven address law, only the phases differ
        a = abs(rng.normal(size=M))+.2; a /= np.linalg.norm(a); L.append(("extra", a*np.exp(2j*np.pi*rng.random((2, M)))))
    a = np.array([1, 2, 1.5, 1, 2, 1.5]); a = a/np.linalg.norm(a); L.append(("extra", np.array([a, a*[1, 1, 1, -1, -1, -1]])))
    a = np.ones(M)/M**.5; L.append(("flat", np.array([a, a*[1, 1, 1, -1, -1, -1]])+0j))   # control: 0.19 is attained
    return L

def item3_one(k):
    kind, (c0, c1) = pairs3()[k]; rng = np.random.default_rng([SEED, k]); d = .05; t0 = time.time()
    Dr = abs(abs(c0)**2-abs(c1)**2).sum()/2; D = (1-abs(c0.conj() @ c1)**2)**.5
    v, ins, gap = colgen(c0, c1, d, rng); t1 = time.time()
    comp, Gf, e = fullcheck(ins, c0, c1); t2 = time.time()
    l = locc(c0, c1, d, rng, starts=3); t3 = time.time()
    _, u = ppt_reduced(c0, c1, d, d, cx=True)
    b = Dr+phi(d)
    return (f"  {k:2d} {kind:6s} {Dr:.4f} {b:8.4f} {D:8.4f} | {l:8.4f} {v:8.4f} {u:8.4f} | {max(l,v)-b:+.4f} {u-b:+.4f} | "
            f"{comp:.0e} {abs(Gf-v):.0e} {e[0]:.4f} {e[1]:.4f} | {t1-t0:.0f}+{t2-t1:.0f}+{t3-t2:.0f}+{time.time()-t3:.0f}s")
HEAD3 = ("ITEM 3. M=6, shifts on every run, mean error 0.05 per row (named address law averaged over x). Frozen: G <= D_rec+0.19\n"
         "   k kind    D_rec    bound  D(joint)|  messages separable PPT dual | best-bound PPT-bound | full-space check: completeness, G, errors")

# ---------------------------------------------------------------- item 4
def ppt_imperfect(z, r, dl):
    """M=4, pointer rows with Fourier weights r.  Only the shifts, X_S^2, the guess flip D_z and
    complex conjugation are used.  Two real 32x32 seeds; sectors of X_S^2."""
    M = 4; X = np.roll(np.eye(M), 1, 0); four = np.exp(2j*np.pi*np.outer(range(M), range(M))/M)/2
    R = (four @ np.diag(r) @ four.conj().T).real; rows = [np.linalg.matrix_power(X, l) @ R[:, 0] for l in range(M)]
    V = np.array([[1, 0, 1, 0], [0, 1, 0, 1], [1, 0, -1, 0], [0, 1, 0, -1]])/2**.5   # rows: basis; sectors 0,1 | 2,3
    Dz = V @ np.diag(z) @ V.T; sec = [V[:2], V[2:]]
    F = [cp.Variable((32, 32), symmetric=True) for _ in sec]; cons = [f >> 0 for f in F]
    perm = {}
    for ax in range(3):
        idx = np.arange(1024).reshape(2, 4, 4, 2, 4, 4); perm[ax] = np.swapaxes(idx, ax, ax+3).reshape(-1)
        for f in F: cons.append(cp.reshape(cp.reshape(f, (1024,), order="C")[perm[ax]], (32, 32), order="C") >> 0)
    ncone = len(cons)
    # completeness: Fourier-free form, sum over shifts of F + D F D = 1.  D maps sectors to sectors.
    def twirlfun(Q):   # tr[ Q . (F + D F D) ] as coefficients on each sector, Q on V-basis S (x) A (x) B
        Dk = kron(Dz, np.eye(16)); Q2 = Q+Dk.T @ Q @ Dk; Q2 = (Q2+Q2.T)/2
        return [Q2[32*t:32*t+32, 32*t:32*t+32] for t in (0, 1)]
    rowsC, rhs, seen = [], [], np.zeros((0, 2048))
    for s, t, u, v in product(range(4), range(4), range(4), range(4)):
        e = np.zeros((4, 4)); e[s, t] = 1
        q = twirlfun(kron(e, np.linalg.matrix_power(X, u), np.linalg.matrix_power(X, v)))
        rowsC.append(np.r_[q[0].ravel(), q[1].ravel()]); rhs.append(float(s == t and u == 0 and v == 0))
    Cm = np.array(rowsC); rhs = np.array(rhs)   # sum over all a,b of the shifted seed has matrix element = this trace
    from scipy.linalg import qr
    _, rr, pv = qr(Cm.T, mode="economic", pivoting=True); rk = int((abs(np.diag(rr)) > 1e-9).sum()); sel = pv[:rk]
    assert np.linalg.matrix_rank(np.c_[Cm, rhs]) == rk
    x = cp.hstack([cp.reshape(f, (1024,), order="C") for f in F])
    cons.append(sp.csr_matrix(Cm[sel]) @ x == rhs[sel])
    I = np.eye(4); obj = np.zeros((64, 64)); ca = obj.copy(); cb = obj.copy(); VV = kron(V, np.eye(16))
    for sgn, c in ((1, np.ones(4)/2), (-1, z/2)):       # seed is for guess 0; G = P(0|0)-P(0|1)
        for w in (VV @ states(c, M, rows).reshape(16, 64).T).T: obj += sgn*np.outer(w, w)
    for i, h in product(range(4), range(4)):
        w = VV @ kron(I[i], rows[0], rows[h]); ca += np.outer(w, w)/4; w = VV @ kron(I[i], rows[h], rows[0]); cb += np.outer(w, w)/4
    bl = lambda Q: np.r_[Q[:32, :32].ravel(), Q[32:, 32:].ravel()]
    tw = lambda Q: np.concatenate([q.ravel() for q in twirlfun(Q)])
    cons += [tw(ca) @ x >= 1-dl, tw(cb) @ x >= 1-dl]
    pr = cp.Problem(cp.Maximize(bl(obj) @ x), cons); pr.solve(solver=cp.CLARABEL)
    lam = [max(0, float(cons[-2].dual_value)), max(0, float(cons[-1].dual_value))]
    C = bl(obj)+lam[0]*tw(ca)+lam[1]*tw(cb)
    for t in range(2, ncone):
        ax, s = divmod(t-2, 2); C[1024*s+perm[ax]] += pos(cons[t].dual_value).ravel()
    best = np.inf; trF = float(sum(np.trace(f.value) for f in F))
    for sg in (1, -1):
        y = sg*cons[ncone].dual_value; K = C-y @ Cm[sel]
        eps = max(0, max(np.linalg.eigvalsh((lambda k: (k+k.T)/2)(K[1024*s:1024*(s+1)].reshape(32, 32)))[-1] for s in (0, 1)))
        best = min(best, y @ rhs[sel]+2*eps-sum(lam)*(1-dl))    # tr F = 64/16/2 = 2 for every feasible seed
    return pr.value, best, trF

def item4_one(a):
    z, dl, v2 = a; z = np.array(z); v = .2; r = np.sqrt(1+2*v*np.cos(np.pi/2*np.arange(4))+v2*(-1.)**np.arange(4)); rng = np.random.default_rng([SEED, int(1000*dl)])
    pv, u, tr = ppt_imperfect(z, r, dl); assert abs(tr-2) < 1e-6
    l = locc(np.ones(4)/2+0j, z/2+0j, dl, rng, starts=3, r=r)
    return f"  {''.join('+-'[int(k<0)] for k in z)}  {dl:.2f}  {v2:.2f}  {phi(dl):.4f} | {l:.5f} {pv:.5f} {u:.5f} | {u-phi(dl):+.5f}"
def head4():
    r = np.sqrt(1+.4*np.cos(np.pi/2*np.arange(4)))
    return ("ITEM 4. M=4, cyclic neighbour overlap 0.2, second neighbours v2. Untouched row's best reading error (v2=0) "
            f"{1-r.mean()**2:.5f}. Frozen: G <= 4d(1-d)\n  sign   d     v2    bound  | messages  PPT     PPT dual | dual-bound")
ARGS4 = [((1, 1, -1, -1), d, 0.) for d in (.03, .05, .1, .2)]+[((1, -1, 1, -1), d, 0.) for d in (.05, .1)]+[((1, 1, -1, -1), d, .04) for d in (.05, .1)]

# ---------------------------------------------------------------- unfrozen extra
def extra(out):
    print("UNFROZEN EXTRA (not part of P58). 'Ask before erasing', every branch from its Kraus operators", file=out)
    print("   M    y    | shifts on calibration only: G, 4d(1-d) at worst d | shifts on every run: G as written, G with best guess rule | "
          "errors: equal, worst, average | 4d(1-d) at average d", file=out)
    y6 = brentq(lambda y: y*y/(1+y)-.1, .1, .9)
    for M, y in ((4, 1/9), (4, .5), (6, .1), (6, y6), (6, 1.)):
        z = np.array([1]*(M//2)+[-1]*(M//2)); plus, minus = range(M//2), range(M//2, M); I = np.eye(M)
        Four = np.exp(2j*np.pi*np.outer(range(M), range(M))/M)/M**.5
        ms = list(permutations(minus)); cs = [np.ones(M)/M**.5, z/M**.5]
        P0 = np.zeros((2, 2)); Pv = np.zeros((2, 2)); err = np.zeros((M, M, 2)); tv = 0
        V = [states(c, M).reshape(-1, M, M, M) for c in cs]
        for m in ms:
            prs = [(a, b) for a, b in zip(plus, m)]; pr_of = {q: n for n, t in enumerate(prs) for q in t}
            for a, b in product(range(M), repeat=2):
                if pr_of[a] != pr_of[b]: continue      # announced pairs differ: both read, no error
                for k in prs[pr_of[a]]:
                    pk = 1/(1+y) if a == k else y/(1+y); yes = 1. if b == k else y
                    err[a, b] += np.array([a != k, b != k])*pk*yes/len(ms)
            for k in range(M):
                l = [q for q in prs[pr_of[k]] if q != k][0]
                Kk = (np.outer(I[k], I[k])+y**.5*np.outer(I[l], I[l]))/(1+y)**.5
                Yes = np.outer(I[k], I[k])+y**.5*np.outer(I[l], I[l])
                for f in range(M):
                    ph = np.exp(2j*np.pi*f*np.arange(M)/M)
                    for sa, sb in product((1, -1), repeat=2):
                        va = (I[k]+sa*I[l])/2**.5 @ Kk; vb = ((I[k]+sb*I[l])/2**.5*ph) @ Yes
                        pb = [abs(np.einsum("i,j,k,nijk->n", Four[:, f].conj(), va, vb, V[x]))**2/len(ms) for x in (0, 1)]
                        gs = int(sa*sb < 0)
                        for x in (0, 1): P0[x, gs] += pb[x][0]; Pv[x, gs] += pb[x].mean()
                        tv += max(0, pb[1].mean()-pb[0].mean())
        # non-test branches carry only diagonal label data, the same for both settings
        w, av = err.max(), err.mean(); eq = max(err[i, i].max() for i in range(M))
        G0, G1 = P0[1, 1]-P0[0, 1], Pv[1, 1]-Pv[0, 1]
        print(f"   {M} {y:.4f} | {G0:.4f} {phi(w):.4f} | {G1:.4f} {tv:.4f} | {eq:.4f} {w:.4f} {av:.4f} | {phi(av):.4f}", file=out)

def call(a):
    f, k = a; b = io.StringIO(); t = time.time()
    if f in ("part1", "part2", "extra"): globals()[f](b); s = b.getvalue()
    else: s = globals()[f](k if f == "item3_one" else ARGS4[k])+"\n"
    return s, time.time()-t

if __name__ == "__main__":
    if len(sys.argv) > 1:
        n = sys.argv[1]; k = int(sys.argv[2]) if len(sys.argv) > 2 else None
        s, t = call((n, k)); print(s, f"{t:.1f}s"); sys.exit()
    import multiprocessing as mp
    t0 = time.time(); jobs = [("item3_one", k) for k in range(16)]+[("item4_one", k) for k in range(len(ARGS4))]+[("part1", 0), ("part2", 0), ("extra", 0)]
    with mp.Pool(4) as P: R = dict(zip(jobs, P.map(call, jobs, chunksize=1)))
    g = lambda n: "".join(R[j][0] for j in jobs if j[0] == n)
    txt = "\n".join([g("part1"), g("part2"), HEAD3+"\n"+g("item3_one"), head4()+"\n"+g("item4_one"), g("extra")])
    txt += f"\nseed {SEED}; wall time {time.time()-t0:.0f} s on 4 processes\n"
    open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "holdout2.txt"), "w").write(txt); print(txt)
