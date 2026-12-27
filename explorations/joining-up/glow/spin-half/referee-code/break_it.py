import numpy as np
from kicks import *
rng = np.random.default_rng(3)
def kick(M, lo=.1):
    while 1:
        p1 = np.r_[rng.normal()*M/2+M/2, rng.normal(size=3)*M]; p2 = np.array([M,0,0,0])-p1
        if dot(p1,p1) < -lo and dot(p2,p2) < -lo: return p1, p2
P = {True: JProj(True, nth=30), False: JProj(False, nth=30)}
mats = {'Dirac': Dirac(1.), 'light': Vector(0.), 'Proca': Vector(1.)}
print("4. First-order strengths from the pair amplitude at rest, T_ij, integrated over directions")
for name, mat in mats.items():
    J = P[name == 'Dirac']; M = 3.3; s = M*M; k = np.sqrt(s/4-mat.m**2)
    q = np.concatenate([np.full((len(J.n),1),M/2), k*J.n],-1)+0j; qp = q*np.array([1,-1,-1,-1])
    T = -2*np.einsum('nsi,nxij,njt->nstx', mat.out1(q), mat.S1(basis, q, -qp), mat.in2(qp))
    T = np.einsum('nstx,xab->nstab', T, basis)
    sp = T[..., 1:, 1:]; tr = np.einsum('nstaa->nst', sp)
    tl = sp-np.einsum('nst,ab->nstab', tr, np.eye(3))/3
    w = J.w/(4*np.pi); R2 = (w@(abs(tl)**2).sum((1,2,3,4))); R0 = (w@(abs(tr)**2).sum((1,2)))/3
    print(f"  {name}: |T_0a|/|T_ij| {abs(T[...,0,:]).max()/abs(sp).max():.0e}, R2 = {R2:.6f}, R0 = {R0:.6f}", end='; ')
    if name == 'Dirac': print(f"proof's (s-4)(8+3s)/6 = {(s-4)*(8+3*s)/6:.6f}, 2(s-4)/3 = {2*(s-4)/3:.6f}")
    elif name == 'light': print(f"2 s^2 = {2*s*s:.6f}")
    else: print()
def tens(mat, J, M, p1, p2):
    X = amp(mat, J.n+0j, M, p1, p2, contact=False); return X-J.low(X)
def F(p, f): return Fmat(p, *f)
print("5. Can any mix at each kick make t vanish? Functions t_ij(n) for (f2,f0) x (f2,f0), each scaled to 1: least/greatest singular value, and")
print("   the least |t|-integral over all mixes, relative to the greatest, free at both kicks")
from scipy.optimize import minimize
for name, mat in mats.items():
    J = P[name == 'Dirac']; sv = []; mn = []
    for i in range(12):
        M = 2*mat.m+.2+abs(rng.normal())*3; p1, p2 = kick(M); X3 = tens(mat, J, M, p1, p2)
        t = np.array([[tfun(X3, X3.conj(), F(p1,a), F(p2,b)).real for b in np.eye(2)] for a in np.eye(2)])
        if name != 'light': t = t/np.sqrt((t**2@J.w))[..., None]   # each of the four scaled to size 1
        fl = t.reshape(4,-1)
        if name == 'light':
            sv.append(max(abs(fl[1:]).max(), 0)/abs(fl[0]).max()); mn.append((J.w@abs(fl[0]))); continue
        sv.append(np.linalg.svd(fl*np.sqrt(J.w), compute_uv=False)[[3,0]]); sv[-1] = sv[-1][0]/sv[-1][1]
        g = lambda z: J.w@abs(np.einsum('a,b,abn->n',[np.cos(z[0]),np.sin(z[0])],[np.cos(z[1]),np.sin(z[1])],t))
        vals = [g((a,b)) for a in np.linspace(0,np.pi,25) for b in np.linspace(0,np.pi,25)]
        i0 = np.argmin(vals); best = minimize(g, [np.linspace(0,np.pi,25)[i0//25], np.linspace(0,np.pi,25)[i0%25]], method='Nelder-Mead').fun
        mn.append(best/max(vals))
    if name == 'light': print(f"  light: f0 parts relative to f2 part {max(sv):.0e}; f2 bound non-zero in all 12: {min(mn)>0}")
    else: print(f"  {name}: least singular ratio {min(sv):.1e}, least integral ratio {min(mn):.1e}")
print("6. Tuned mix f0 = f2 (8 - 3x)/2 for Dirac: |t| integral, no double pole expected, relative to f2=f0=1 with the same f2")
J = P[True]
r = []
for i in range(10):
    M = 2.2+abs(rng.normal())*3; p1, p2 = kick(M); X3 = tens(mats['Dirac'], J, M, p1, p2); tu = lambda p: (1., (8+3*dot(p,p))/2)
    a = J.w@abs(tfun(X3, X3.conj(), F(p1,tu(p1)), F(p2,tu(p2)))); b = J.w@abs(tfun(X3, X3.conj(), F(p1,(1,1)), F(p2,(1,1)))); r.append(a/b)
print("   ratios", np.round(r, 3))
print("7. Bound against a framed noise: N = |F| dressed with extra positive parts and rest frames; chance / bound >= 1")
def absF(Fm, p):   # a least N with a rest frame: |F| in a basis that is orthonormal in the cosmic frame, not in p's
    U,_,Vt = np.linalg.svd((eta@p)[None]); V = Vt[1:]  # contravariant v with p.v=0
    b2 = []
    for i in range(3):
        for j in range(i,3): b2.append((np.outer(V[i],V[j])+np.outer(V[j],V[i]))/2)
    C = np.array([[np.sum(x*y) for y in basis] for x in b2]); Q,_ = np.linalg.qr(C.T)
    f = Q.T@Fm@Q; e, W = np.linalg.eigh(f); W = Q@W
    return W@np.diag(abs(e))@W.T, Q@f@Q.T
r = []; r2 = []
for name, mat in mats.items():
    J = P[name == 'Dirac']
    for i in range(4):
        M = 2*mat.m+.5+abs(rng.normal())*2; p1, p2 = kick(M); X3 = tens(mat, J, M, p1, p2)
        F1, F2 = F(p1, rng.normal(size=2)), F(p2, rng.normal(size=2))
        # T has upper indices here through the basis; conserved T satisfies p_a T^{ab}=0
        N1, e1 = absF(F1, p1*1.); N2, e2 = absF(F2, p2*1.)
        r.append(np.min(tfun(X3, X3.conj(), N1, N2).real/abs(tfun(X3, X3.conj(), F1, F2)))); r2.append(abs(tfun(X3, X3.conj(), e1, e2)/tfun(X3, X3.conj(), F1, F2)-1).max())
print("   least chance/bound at any direction:", round(min(r), 6), " (only the conserved part of F matters: error", f"{max(r2):.0e})")
print("8. Vector contact operators: J >= 3 share of A_a A_b, F_ab F_cd with all indices free")
J = P[False]
for name in ('light', 'Proca'):
    mat = mats[name]; M = 3.1; k = np.sqrt(M*M/4-mat.m**2); q = np.concatenate([np.full((len(J.n),1),M/2),k*J.n],-1)+0j; qp = q*np.array([1,-1,-1,-1])
    a, b = mat.pol(q), mat.pol(qp); fa = np.einsum('nabm,nsm->nsab', mat.Fm(q), a); fb = np.einsum('nabm,nsm->nsab', mat.Fm(qp), b)
    nr = lambda X: np.sqrt(J.w@(abs(X.reshape(len(J.w),-1))**2).sum(1))
    FF = np.einsum('nsab,ntcd->nstabcd', fa, fb); AA = np.einsum('nsa,ntb->nstab', a, b)
    print(f"  {name}: FF {nr(FF-J.low(FF))/nr(FF):.0e}"+('' if name=='light' else f", AA {nr(AA-J.low(AA))/nr(AA):.0e}"))
