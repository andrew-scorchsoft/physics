"""Second code for the two-kick trace: chiral representation, helicity states, Wigner d functions, kicks along z, m = 1.
Pole diagrams only, no contact term.  Total angular momentum J <= 2 is removed one helicity amplitude at a time."""
import numpy as np
from wigner import dJ
eta = np.diag([1., -1, -1, -1]); dot = lambda a, b: a@eta@b
def kicks(w, w1, k): return np.array([w1, 0, 0, k]), np.array([2*w-w1, 0, 0, -k])
def grid(n):
    global xg, wg, th
    xg, wg = np.polynomial.legendre.leggauss(n); th = np.arccos(xg)
grid(80)
sig = [np.eye(2, dtype=complex), np.array([[0, 1], [1, 0]], complex), np.array([[0, -1j], [1j, 0]]), np.diag([1.+0j, -1])]
G = [np.block([[np.zeros((2, 2)), sig[0]], [sig[0], np.zeros((2, 2))]])]+[np.block([[np.zeros((2, 2)), a], [-a, np.zeros((2, 2))]]) for a in sig[1:]]
def sl(k): return k[0]*G[0]-k[1]*G[1]-k[2]*G[2]-k[3]*G[3]
def tr2(w, p1, p2, F1, F2):
    """t(theta) for each pair of (f2, f0) in F1, F2"""
    k = np.sqrt(w*w-1); Q1, Q2 = np.sqrt(-dot(p1, p1)), np.sqrt(-dot(p2, p2))
    ep = np.array([0, 1, 1j, 0])/np.sqrt(2); em = np.array([0, 1, -1j, 0])/np.sqrt(2)
    B = [[(ep, 1), (em, -1), (np.array([p[3], 0, 0, p[0]])/Q, 0)] for p, Q in ((p1, Q1), (p2, Q2))]; nrm = np.array([-1, -1, 1.])
    out = np.zeros((2, 2, 3, 3, 3, 3, len(th)), complex); H = (.5, -.5)
    for t_, a in enumerate(th):
        n = np.array([np.sin(a), 0, np.cos(a)]); q = np.r_[w, k*n]; r = np.r_[w, -k*n]
        R = np.array([[np.cos(a/2), -np.sin(a/2)], [np.sin(a/2), np.cos(a/2)]])
        U = [np.r_[np.sqrt(w-2*l*k)*R[:, i], np.sqrt(w+2*l*k)*R[:, i]].conj()@G[0] for i, l in enumerate(H)]
        V = [np.r_[np.sqrt(w+2*l*k)*R[:, i], -np.sqrt(w-2*l*k)*R[:, i]] for i, l in enumerate(H)]
        for (x1, x2, first) in ((p1, p2, 0), (p2, p1, 1)):
            l = q-x1; D = 1-dot(l, l); S = (sl(l)+np.eye(4))/D; Ka, Kb = q+l, l-r
            sa = [[(sl(B[first][i][0])*dot(B[first][j][0], Ka)+sl(B[first][j][0])*dot(B[first][i][0], Ka))/4 for j in range(3)] for i in range(3)]
            sb = [[(sl(B[1-first][i][0])*dot(B[1-first][j][0], Kb)+sl(B[1-first][j][0])*dot(B[1-first][i][0], Kb))/4 for j in range(3)] for i in range(3)]
            for h1 in range(2):
                for h2 in range(2):
                    lft = [[U[h1]@sa[i][j]@S for j in range(3)] for i in range(3)]; rgt = [[sb[i][j]@V[h2] for j in range(3)] for i in range(3)]
                    v = np.einsum('ijs,kls->ijkl', np.array(lft), np.array(rgt))
                    out[h1, h2, ..., t_] += v if first == 0 else v.transpose(2, 3, 0, 1)
    wt = [1, -1, 0]
    for h1 in range(2):
        for h2 in range(2):
            for i, j, a, b in np.ndindex(3, 3, 3, 3):
                M = wt[i]+wt[j]+wt[a]+wt[b]; lam = int(H[h1]-H[h2])
                f = out[h1, h2, i, j, a, b]
                out[h1, h2, i, j, a, b] = f-sum((2*J+1)/2*np.sum(wg*f*dJ(J, M, lam, th))*dJ(J, M, lam, th) for J in range(3))
    N2 = np.einsum('i,j->ij', nrm, nrm)
    def L(f2, f0): # acts on (ij),(i'j') in the basis with metric diag(nrm)
        I = np.einsum('ik,jl->ijkl', np.diag(nrm), np.diag(nrm)); I = (I+I.transpose(0, 1, 3, 2))/2; eps = np.array([[0, 1, 0], [1, 0, 0], [0, 0, 0]])
        tv = np.zeros((3, 3)); tv[0, 1] = tv[1, 0] = -1; tv[2, 2] = 1                          # trace of X = sum tv_ij X_ij
        return f2*(I-np.einsum('ij,kl->ijkl', tv, tv)/3)-f0/6*np.einsum('ij,kl->ijkl', tv, tv)
    return [np.einsum('xyijabt,ijkl,abcd,xyklcdt->t', out, L(*f), L(*g), out.conj(), optimize=True) for f, g in zip(F1, F2)]
