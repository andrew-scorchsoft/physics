"""First-order strengths, the crossing rule, and spin-1 matter (massive vector, light).  m = 1 or 0.
T = the one-kick vertex between two lines.  p2 = p1-type kicks are spacelike unless said.  Metric (+,-,-,-).
A(Q^2) = sum over spins of f2 (T.T - |tr T|^2/3) - (f0/6)|tr T|^2 between two real lines a kick apart (Q^2 > 0).
R2(s), R0(s): the same two sums for making a pair of invariant mass^2 s, so they are >= 0."""
import numpy as np
from numpy.polynomial import polynomial as P
from wigner import dJ
eta = np.diag([1., -1, -1, -1]); dot = lambda a, b: a@eta@b; E = np.einsum
def Tvec(k1, k2, m):
    """T_{ab} for two spin-1 lines, both momenta incoming, as coefficient of e1^c e2^d; all indices down"""
    a, b = eta@k1, eta@k2                                          # F_xy = k_x e_y - k_y e_x  (the i's give -1 below)
    F = lambda k: E('x,yc->xyc', k, eta)-E('y,xc->xyc', k, eta)
    f, g = F(a), F(b); T1 = E('xzc,zw,ywd->xycd', f, eta, g); T1 = T1+T1.transpose(1, 0, 2, 3)
    FF = E('xzc,xy,zw,ywd->cd', f, eta, eta, g); M = E('xc,yd->xycd', eta, eta)
    return T1-E('xy,cd->xycd', eta, FF)/2+m*m*(M+M.transpose(1, 0, 2, 3)-E('xy,cd->xycd', eta, eta))
def pol(k, m, ref=None):
    """polarisation sum, indices up"""
    return -eta+(np.outer(k, k)/m**2 if m else 0)
def sums(k1, k2, m):
    T = Tvec(k1, k2, m); S = [pol(k, m) for k in (k1, k2)]; U = E('xycd,xa,yb->abcd', T, eta, eta); t = E('xycd,xy->cd', T, eta)
    return E('abcd,abef,ce,df', U, T, *S), E('cd,ef,ce,df', t, t, *S)
if __name__ == '__main__':
    print("1. spin 1, exact polynomials in x = Q^2, spacelike (x > 0) and pair making (x = -s): sum(T.T - |tr|^2/3), sum |tr|^2")
    for m in (1., 0.):
        v = []; xs = np.array([.3, .8, 1.5, 2.2, 3.1, 4.4])
        for x in xs:                                                # incoming k, outgoing l = k - p
            k = np.sqrt(x)/2; w = np.sqrt(m*m+k*k+.7); a = np.array([w, np.sqrt(.7), 0, k]); b = np.array([w, np.sqrt(.7), 0, -k]); v.append(sums(a, -b, m))
        v = np.array(v); c2 = np.linalg.solve(np.vander(xs, 6, increasing=True), v[:, 0]-v[:, 1]/3); c0 = np.linalg.solve(np.vander(xs, 6, increasing=True), v[:, 1])
        s = 6.3; k = np.sqrt(s/4-m*m); a, b = np.array([np.sqrt(s)/2, 0, 0, k]), np.array([np.sqrt(s)/2, 0, 0, -k]); r = sums(a, b, m)
        print(f"   m={m:g}: spin-2 sum", np.round(c2, 6), " trace sum", np.round(c0, 6)); print(f"      crossing at s={s}: {P.polyval(-s, c2):.6f} vs direct {r[0]-r[1]/3:.6f};  {P.polyval(-s, c0):.6f} vs {r[1]:.6f}")
        if m: print("      least R2, R0 over 4 < s < 400:", *[f"{min(P.polyval(-np.linspace(4.0001, 400, 4000), c)):.3f}" for c in (c2, c0)])
    print("2. massive vector: the matrix left on the inner line, C = a + b (direction of p)^2.  Columns: f2, f0 parts")
    from fractions import Fraction
    for x in (.05, .5, 2., 8., 30.):
        # rest frame of the inner line l = (1,0,0,0); p.l = x/2 up to sign, p = (x/2, 0,0,k)
        l = np.array([1., 0, 0, 0]); p = np.array([x/2, 0, 0, np.sqrt(x+x*x/4)]); q = l+p; T = Tvec(q, -l, 1.); U = E('xycd,xa,yb->abcd', T, eta, eta); t = E('xycd,xy->cd', T, eta)
        c2 = E('abcd,abef,ce->df', U, T, pol(q, 1.)); c0 = E('cd,ef,ce->df', t, t, pol(q, 1.)); c2 = c2-c0/3; c0 = -c0/6
        a_, b_ = np.array([c2[1, 1], c0[1, 1]]), np.array([c2[3, 3]-c2[1, 1], c0[3, 3]-c0[1, 1]]); print(f"   Q^2={x:5.2f}: a = {a_[0]:9.4f} f2 {a_[1]:+9.4f} f0,  b = {b_[0]:9.4f} f2 {b_[1]:+9.4f} f0,  determinant {a_[0]*b_[1]-a_[1]*b_[0]:.4f}")
    print("   light: the same matrix on the two real polarisations of a null inner line, f2 part, divided by Q^4 (expect 1, 0, 0, 1):")
    for x in (.5, 4.):
        k = np.array([1., 0, 0, 1]); q = np.array([2.3, 0, 0, 0]); c = 1-x/(2*2.3); q[1:] = 2.3*np.array([.6*np.sqrt(1-c*c), .8*np.sqrt(1-c*c), c]); T = Tvec(q, -k, 0.); t = E('xycd,xy->cd', T, eta)
        C = (E('abcd,ag,bh,ghef,ce->df', T, eta, eta, T, -eta)-E('cd,ef,ce->df', t, t, -eta)/3)[1:3, 1:3]; print("   Q^2 =", x, np.round(C/x**2, 10).ravel())
    print("3. two kicks, pole diagrams only, J >= 3 kept: conservation, and size of the spin-summed trace.  Kicks along z")
    x, wg = np.polynomial.legendre.leggauss(60); th = np.arccos(x); rng = np.random.default_rng(4)
    for m, name in ((1., 'massive vector'), (0., 'light')):
        for _ in range(3):
            w = (1.3 if m else 1.)*rng.uniform(1, 2); w1 = rng.uniform(.5, 1.5)*w; kk = max(w1, 2*w-w1)*rng.uniform(1.05, 1.6); p1, p2 = np.array([w1, 0, 0, kk]), np.array([2*w-w1, 0, 0, -kk]); k = np.sqrt(w*w-m*m)
            ep, em = np.array([0, 1, 1j, 0])/2**.5, np.array([0, 1, -1j, 0])/2**.5; hel = (1, 0, -1) if m else (1, -1)
            Bs = [np.array([ep, em, np.array([p[3], 0, 0, p[0]])/np.sqrt(-dot(p, p)), p]) for p in (p1, p2)]; X = np.zeros((4, 4, 4, 4, len(hel), len(hel), len(th)), complex); wt = [1, -1, 0, 0]
            for i, a in enumerate(th):
                n = np.array([np.sin(a), 0, np.cos(a)]); e1 = np.array([np.cos(a), 0, -np.sin(a)]); e2 = np.array([0, 1., 0]); q, r = np.r_[w, k*n], np.r_[w, -k*n]
                up = lambda h, sg: np.r_[0, (e1-1j*h*e2)/2**.5] if h else np.r_[k, sg*w*n]/m                  # conjugate polarisations, spin h along n
                e_q = np.array([up(h, 1) for h in hel]); e_r = np.array([up(h, -1) for h in hel])
                Y = 0
                for y1, y2, sw in ((p1, p2, 0), (p2, p1, 1)):
                    l = q-y1; D = (pol(l, m))/(dot(l, l)-m*m); V, U = Tvec(-q, l, m), Tvec(-l, -r, m); y = E('abcd,gc,de,uvef,hf->abuvgh', V, e_q, D, U, e_r, optimize=True); Y = Y+(y if not sw else y.transpose(2, 3, 0, 1, 4, 5))
                X[..., i] = E('abuvgh,ia,jb,ku,lv->ijklgh', Y, Bs[0], Bs[0], Bs[1], Bs[1], optimize=True)
            full = np.abs(X[3]).max()/np.abs(X[:3, :3, :3, :3]).max()
            for i, j, a, b, g, h in np.ndindex(X.shape[:-1]):
                f = X[i, j, a, b, g, h].copy(); M, L = wt[i]+wt[j]+wt[a]+wt[b], hel[g]+hel[h]                 # both spins along n
                for J in range(3): d = dJ(J, M, L, th); X[i, j, a, b, g, h] -= (2*J+1)/2*np.sum(wg*f*d)*d
            nrm = np.array([-1, -1, 1.]); I = E('ik,jl->ijkl', np.diag(nrm), np.diag(nrm)); I = (I+I.transpose(0, 1, 3, 2))/2; tv = np.array([[0, -1, 0], [-1, 0, 0], [0, 0, 1.]]); tt = E('ij,kl->ijkl', tv, tv)
            Z = X[:3, :3, :3, :3]; Fs = (I-tt/3, -tt/6); t = np.array([E('ijabght,ijkl,abcd,klcdght->t', Z, F, H, Z.conj(), optimize=True).real for F in Fs for H in Fs]); sz = np.sum(wg*np.abs(t), 1)
            sv = np.linalg.svd(t*np.sqrt(wg)/np.linalg.norm(t*np.sqrt(wg), axis=1)[:, None], compute_uv=False)[-1] if m else None
            print(f"   {name:14s} p1.X {full:.1e} -> {np.abs(X[3]).max()/np.abs(Z).max():.0e};  integral of |t|, (f2f2, f2f0, f0f2, f0f0): "+' '.join(f'{v:.2e}' for v in sz)+(f";  least singular value {sv:.2e}" if m else ''))
