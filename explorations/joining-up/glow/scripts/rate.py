"""Least pair glow when light feels Einstein's average pull through a classical metric.

Checks, with hbar = c = 1:
 1. Sum over photon pairs of |<2 photons|T_ij|0>|^2 = 2 m^4, equal in all five spin-2 directions,
    so the spectral density is W = m^4/(8 pi) in total.  Done from polarisation vectors, no formula used.
 2. With noise 8 pi G/m^2 in each direction, pairs per unit 4-volume = integral d^4p/(2pi)^4 G m^2.
    Checked in a moving frame by a direct Monte Carlo over photon pairs (q1,q2), using a different route.
 3. Photon energies are spread evenly between (w-k)/2 and (w+k)/2.
Run: OMP_NUM_THREADS=1 python rate.py    (about 20 s)
"""
import numpy as np
rng = np.random.default_rng(3)
def pol(n):
    a = np.where(np.abs(n[:, :1]) < .9, [[1., 0, 0]], [[0, 1., 0]])
    e = np.cross(n, a); e /= np.linalg.norm(e, axis=1)[:, None]
    return e, np.cross(n, e)
def T_amp(q1, e1, q2, e2):
    """<q1 e1, q2 e2| T^{mu nu} |0>, from E = i w e, B = i q x e, full 4x4 tensor"""
    w1 = np.linalg.norm(q1, axis=1)[:, None]; w2 = np.linalg.norm(q2, axis=1)[:, None]
    E1, E2, B1, B2 = 1j*w1*e1, 1j*w2*e2, 1j*np.cross(q1, e1), 1j*np.cross(q2, e2)
    T = np.zeros((len(q1), 4, 4), complex)
    s = np.sum(E1*E2 + B1*B2, 1)
    T[:, 0, 0] = s
    S = np.cross(E1, B2) + np.cross(E2, B1)
    T[:, 0, 1:] = S; T[:, 1:, 0] = S
    o = lambda a, b: a[:, :, None]*b[:, None, :]
    T[:, 1:, 1:] = -(o(E1, E2)+o(E2, E1)+o(B1, B2)+o(B2, B1)) + s[:, None, None]*np.eye(3)
    return T
# 1. rest frame
N = 200000; n = rng.normal(size=(N, 3)); n /= np.linalg.norm(n, axis=1)[:, None]
m = 2.0; q = m/2*n; C = np.zeros((3, 3, 3, 3)); tot = 0
for e1 in pol(q/(m/2)):
    for e2 in pol(-q/(m/2)):
        T = T_amp(q, e1, -q, e2)
        assert np.abs(T[:, 0]).max() < 1e-9          # conserved: no T_0mu when total k = 0
        t = T[:, 1:, 1:]; tot += np.mean(np.sum(abs(t)**2, (1, 2)))
        C += np.einsum('nij,nkl->ijkl', t, t.conj()).real/N
print(f"sum |T|^2 / m^4 = {tot/m**4:.4f}  (expect 2)")
print(f"xy direction: {2*C[0,1,0,1]*1/(tot/5):.3f},  (xx-yy)/sqrt2: {(C[0,0,0,0]+C[1,1,1,1]-2*C[0,0,1,1])/2/(tot/5):.3f}  (expect 1, 1)")
# 2. direct sum over photon pairs, noise fixed covariantly: 8 pi G/m^2 * T_{mu nu}^* T^{mu nu}, G = 1
#    region: k < Lam, mu0 < m < mu
Lam, mu, mu0 = 3.0, 1.0, 0.2
eta = np.diag([-1., 1, 1, 1]); M = 1200000
# sample total p in region, then decay direction in rest frame, boost: measure d3q1 d3q2/(4 w1 w2 (2pi)^6)
# here instead sample q1, q2 directly (no phase-space formula used)
R = (Lam+np.sqrt(Lam**2+mu**2))/2*1.0
def ball(M):
    v = rng.normal(size=(M, 3)); v /= np.linalg.norm(v, axis=1)[:, None]
    return v*(R*rng.random(M)**(1/3))[:, None]
acc = []; Eh = []; Wh = []
for _ in range(12):
    q1 = ball(M); w1 = np.linalg.norm(q1, axis=1)
    # choose q2 at an angle with importance sampling in cos(theta): m^2 = 2 w1 w2 (1-c)
    w2 = R*rng.random(M)**(1/3); xmax = np.minimum(2, mu**2/(2*w1*w2)); x = xmax*rng.random(M); c = 1-x
    f1, f2 = pol(q1/w1[:, None]); ph = 2*np.pi*rng.random(M); s = np.sqrt(np.maximum(0, 1-c*c))
    q2 = w2[:, None]*(c[:, None]*q1/w1[:, None] + (s*np.cos(ph))[:, None]*f1 + (s*np.sin(ph))[:, None]*f2)
    w = w1+w2; k = np.linalg.norm(q1+q2, axis=1); m2 = 2*w1*w2*x
    ok = (k < Lam) & (m2 > mu0**2) & (m2 < mu**2)
    i = np.where(ok)[0]; S = np.zeros(len(i))
    for e1 in pol(q1[i]/w1[i, None]):
        for e2 in pol(q2[i]/w2[i, None]):
            T = T_amp(q1[i], e1, q2[i], e2); Tl = eta@T@eta
            S += np.einsum('nij,nij->n', T.conj(), Tl).real
    wt = (4*np.pi*R**3/3)**2*(xmax[i]/2)/(4*w1[i]*w2[i])/(2*np.pi)**6*0.5*8*np.pi/m2[i]*S
    full = np.zeros(M); full[i] = wt; acc.append(full.mean())
    z = (w1[i]-(w[i]-k[i])/2)/k[i]; Eh.append(z); Wh.append(wt)
acc = np.array(acc)
from scipy import integrate
ex = integrate.dblquad(lambda k, s: k*k/np.sqrt(k*k+s)*s, mu0**2, mu**2, 0, Lam)[0]/(8*np.pi**3)
print(f"pairs per 4-volume / G: photon-pair sum {acc.mean():.4e} +- {acc.std()/np.sqrt(len(acc)):.1e}, formula {ex:.4e}")
print(f"  narrow-cone formula mu^4 Lam^2/(32 pi^3) = {(mu**4-mu0**4)*Lam**2/(32*np.pi**3):.4e}")
h, _ = np.histogram(np.concatenate(Eh), bins=5, range=(0, 1), weights=np.concatenate(Wh)); print("photon energy share across its range (flat = 1):", np.round(h/h.mean(), 3))
# single cut-off
one = integrate.dblquad(lambda k, w: k*k*(w*w-k*k), 0, 1, 0, lambda w: w)[0]*2/(8*np.pi**3)
print(f"single cut-off w < Lam: pairs = {one:.4e} G Lam^6;  energy rate = {integrate.dblquad(lambda k,w: w*k*k*(w*w-k*k),0,1,0,lambda w:w)[0]*2/(8*np.pi**3):.4e} G Lam^7;  old T00-only result {1/(2100*np.pi**3):.4e} G Lam^7")
