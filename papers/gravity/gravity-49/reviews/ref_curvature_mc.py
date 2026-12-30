#!/usr/bin/env python3
"""Referee's independent test. Integrates the Euler density of Nakajima's metric over the centred moduli space
M_k (Hilbert scheme of k points on C^2, real dimension 4(k-1)) with no regulator, no localisation and no Kummer gluing.
Expected: sum_{d|k} 1/d (3/2, 4/3) if the comment is right; p(k) (2, 3) if the full Euler number is right.
Method: points (x_i,y_i) in C^2 -> solve the real ADHM equation (Newton) -> exact curvature of the hyperkaehler
quotient (Gauss + O'Neill) -> top Chern form -> importance sampling. The holomorphic symplectic form is
sum dx_i dy_i, so the Riemannian volume is flat Lebesgue measure on the points, divided by k!.
Run: python3 ref_curvature_mc.py k N nu scale seed"""
import sys, math, itertools, time
import numpy as np
k, N, nu, sc, seed = int(sys.argv[1]), int(float(sys.argv[2])), float(sys.argv[3]), float(sys.argv[4]), int(sys.argv[5])
rng = np.random.default_rng(seed); d = k-1; n = 2*d            # n complex dimensions
H = np.array([[1/math.sqrt(j*(j+1)) if i < j else (-j/math.sqrt(j*(j+1)) if i == j else 0) for i in range(k)] for j in range(1, k)])
def basis(k):                                                  # orthonormal hermitian basis
    b = []
    for i in range(k):
        for j in range(k):
            m = np.zeros((k, k), complex)
            if i == j: m[i, i] = 1
            elif i < j: m[i, j] = m[j, i] = 1/math.sqrt(2)
            else: m[i, j] = 1j/math.sqrt(2); m[j, i] = -1j/math.sqrt(2)
            b.append(m)
    return np.array(b)
T = basis(k); K = k*k
dag = lambda m: np.conj(np.swapaxes(m, -1, -2))
def act(t, B1, B2, I, J):                                      # complexified action, t: (K,k,k), fields batched
    B1, B2, I, J = (z[:, None] for z in (B1, B2, I, J))
    return t@B1-B1@t, t@B2-B2@t, t@I, -J@t
def flat(p): return np.concatenate([z.reshape(*z.shape[:-2], -1) for z in p], -1)
def solve(x, y):                                               # B = g diag g^-1, I = g(1..1), J = 0, zeta = 1
    M = len(x); g = np.broadcast_to(np.eye(k, dtype=complex), (M, k, k)).copy()
    # start: rescaled Gram-Schmidt frame is not needed; damped Newton on the convex Kempf-Ness function
    X = np.zeros((M, k, k), complex); Y = X.copy(); i = np.arange(k); X[:, i, i] = x; Y[:, i, i] = y; e = np.ones((M, k, 1), complex)
    def F(g):
        gi = np.linalg.inv(g); s = np.linalg.slogdet(g)[1]
        return (np.abs(g@X@gi)**2).sum((1, 2))+(np.abs(g@Y@gi)**2).sum((1, 2))+(np.abs(g@e)**2).sum((1, 2))-2*s
    f = F(g)
    for it in range(200):
        gi = np.linalg.inv(g); B1, B2, I = g@X@gi, g@Y@gi, g@e; J = np.zeros((M, 1, k), complex)
        mu = B1@dag(B1)-dag(B1)@B1+B2@dag(B2)-dag(B2)@B2+I@dag(I)-np.eye(k)
        r = np.einsum('aij,mji->ma', T, mu).real; err = np.abs(r).max()
        if err < 1e-11: break
        V = flat(act(T, B1, B2, I, J)); L = 2*np.einsum('mai,mbi->mab', V.conj(), V).real
        s = -np.linalg.solve(L, r[..., None])[..., 0]; st = np.minimum(1, 1.5/np.linalg.norm(s, axis=1)); slope = 2*(r*s).sum(1)
        for _ in range(40):
            S = np.einsum('ma,aij->mij', s*st[:, None], T); w, U = np.linalg.eigh(S); gn = (U*np.exp(w)[:, None, :])@dag(U)@g
            fn = F(gn); bad = fn > f+1e-4*st*slope+1e-10*(1+np.abs(f))
            if not bad.any(): break
            st = np.where(bad, st/2, st)
        g = gn; f = fn
    return B1, B2, I, J, np.abs(r).max(1)
def euler(x, y):
    B1, B2, I, J, err = solve(x, y); M = len(x); D = 2*K+2*k
    # real structures on V = (B1,B2,I,J): i ; j:(B1,B2,I,J) -> (-B2^+, B1^+, -J^+, I^+)
    def jj(p): return (-dag(p[1]), dag(p[0]), -dag(p[3]), dag(p[2]))
    def re(v): return np.concatenate([v.real, v.imag], -1)
    def unflat(v): return (v[..., :K].reshape(*v.shape[:-1], k, k), v[..., K:2*K].reshape(*v.shape[:-1], k, k), v[..., 2*K:2*K+k, None], v[..., None, 2*K+k:])
    A = act(1j*T, B1, B2, I, J); fr = [flat(A), 1j*flat(A), flat(jj(A)), 1j*flat(jj(A))]          # normal directions I_a xi p
    Nn = np.concatenate([re(v) for v in fr], 1)                                                    # (M,4K,2D)
    tr = np.zeros((2, D), complex); tr[0, :K] = np.eye(k).ravel(); tr[1, K:2*K] = np.eye(k).ravel()
    Nt = np.broadcast_to(re(np.concatenate([tr, 1j*tr]))[None], (M, 4, 2*D))
    # horizontal space, as complex vectors: orthogonal complement (complex) of xi p, j xi p and the centre of mass
    C = np.concatenate([fr[0], fr[2], np.broadcast_to(tr[None], (M, 2, D))], 1)
    U, s, Vh = np.linalg.svd(C.conj()); E = Vh[:, 2*K+2:].conj()                                      # (M,n,D) unitary frame; <c,E>=0
    assert E.shape[1] == n
    L = np.einsum('mai,mbi->mab', fr[0].conj(), fr[0]).real; Li = np.linalg.inv(L)
    # S^a_i(X,Y) = Re< I_a xi_i X, Y > extended complex-bilinearly. Real frame: E and iE.
    Er = np.concatenate([E, 1j*E], 1); Ef = tuple(z[:, :, None] for z in unflat(Er))                # (M,2n,1,..)
    t = 1j*T; xi = (t@Ef[0]-Ef[0]@t, t@Ef[1]-Ef[1]@t, t@Ef[2], -Ef[3]@t)                             # (M,2n,K,..)
    x0 = flat(xi); xj = flat(jj(xi)); S = []
    for v in (x0, 1j*x0, xj, 1j*xj): S.append(np.einsum('mpai,mqi->mapq', v.conj(), Er).real)
    if check: print('  symmetry of II, antisymmetry of A:', max(np.abs(S[a]-np.swapaxes(S[a], 2, 3)).max() for a in (1, 2, 3)), np.abs(S[0]+np.swapaxes(S[0], 2, 3)).max())
    G = lambda a, b, s: np.einsum('mab,mapq,mbrs->mpqrs', Li, S[a], S[b])
    R = 0
    for a in (1, 2, 3):
        q = G(a, a, 0); R = R+np.einsum('mpsqr->mpqrs', q)-np.einsum('mprqs->mpqrs', q)
    q = G(0, 0, 0); R = R-2*q+np.einsum('mqrps->mpqrs', q)-np.einsum('mprqs->mpqrs', q)              # R(X,Y,Y,X) = sectional curvature
    if check:
        print('  Bianchi', np.abs(R+np.einsum('mqrps->mpqrs', R)+np.einsum('mrpqs->mpqrs', R)).max(), ' Ricci', np.abs(np.einsum('mpqqs->mps', R)).max(), ' size', np.abs(R).max())
    # complex components: slots (i, jbar | k, lbar), epsilon_i = (E_i - i J E_i)/sqrt2 and d_k = (E_k - i J E_k)/2
    P = np.concatenate([np.eye(n), -1j*np.eye(n)], 1)                                               # rows: E_i - i JE_i
    Rc = np.einsum('mpqrs,kp,lq,ir,js->mijkl', R, P/2, P.conj()/2, P/math.sqrt(2), P.conj()/math.sqrt(2), optimize=True)
    perm = list(itertools.permutations(range(n))); sg = [round(np.linalg.det(np.eye(n)[list(p)])) for p in perm]
    out = np.zeros(M, complex); a = np.arange(n)
    pa = np.array(perm); sg = np.array(sg)
    for p, s1 in zip(perm, sg):
        for q_, s2 in zip(perm, sg):
            pr = np.ones((M, len(perm)), complex)
            for i in range(n): pr = pr*Rc[:, i, p[i], q_[i], :][:, pa[:, i]]
            out += s1*s2*(pr*sg).sum(1)
    return (out.real/math.pi**n)*1.0, np.abs(out.imag).max(), err
check = True; t0 = time.time(); D4 = 4*d; W = []; Rad = []; Mn = []; res = 0; im = 0; done = 0
while done < N:
    M = min(2000 if k < 4 else 100, N-done)
    z = rng.standard_normal((M, D4)); u = rng.chisquare(nu, M)/nu; v = sc*z/np.sqrt(u)[:, None]; r2 = (v**2).sum(1)
    lq = math.lgamma((nu+D4)/2)-math.lgamma(nu/2)-D4/2*math.log(nu*math.pi)-D4*math.log(sc)-(nu+D4)/2*np.log1p(r2/(nu*sc**2))
    v = v.reshape(M, 4, d)@H; x = v[:, 0]+1j*v[:, 1]; y = v[:, 2]+1j*v[:, 3]
    e, im_, err = euler(x, y); check = False; res = max(res, err.max()); im = max(im, im_)
    W.append(e*np.exp(-lq)/math.factorial(k)); Rad.append(np.sqrt(r2)); done += M
W = np.concatenate(W); Rad = np.concatenate(Rad); m = W.mean(); s = W.std()/math.sqrt(len(W))
print(f'k={k} N={N} nu={nu} scale={sc} seed={seed}: integral = {m:+.4f} +- {s:.4f}   worst ADHM residual {res:.1e}, imaginary part {im:.1e}, biggest single share {np.abs(W).max()/abs(W.sum()):.3f}, t={time.time()-t0:.0f}s')
for lo, hi in ((0, 2), (2, 4), (4, 8), (8, 16), (16, 32), (32, 1e9)):
    c = (Rad >= lo)&(Rad < hi); print(f'   from size {lo}-{hi:g}: {(W*c).mean():+.5f} +- {(W*c).std()/math.sqrt(len(W)):.5f}  ({c.sum()} points)')
