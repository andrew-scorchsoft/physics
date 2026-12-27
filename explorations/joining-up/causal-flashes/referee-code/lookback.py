"""Referee's code. Shares nothing with ../scripts.
Lemma 4 on a radial lattice, by exact projection instead of trial functions. Spherical waves, u = r phi on r = a, 2a, ...
Smearing g: centred at the origin of space-time, a bump of radius 1 in space and half-width 1 in time. Everything in the past of
ALL of g is, on the slice t = -T, the ball r < T - 2. The best e lives there. b = (g + i e)/2 is what's left over.
Prints ||b||/||g/2|| , with the weight (1+P0)^(1/2) too, and the largest |b(k)| of the left-over, momentum by momentum."""
import numpy as np, sys
from scipy.linalg import cho_factor, cho_solve
a, Rmax = float(sys.argv[1]) if len(sys.argv) > 1 else .06, 72.; N = int(Rmax/a); r = a*np.arange(1, N + 1)
n = np.arange(1, N + 1); kk = n*np.pi/((N + 1)*a); S = np.sqrt(2/(N + 1))*np.sin(np.outer(n, n)*np.pi/(N + 1))
bump = lambda u: np.where(abs(u) < 1, np.exp(1 - 1/np.maximum(1 - u*u, 1e-300)), 0.)
t = (np.arange(4000) + .5)/2000 - 1
prof = r*bump(r)*a**.5
print(f"lattice step {a}. ||b||/||g/2|| for looking back T, best possible (lower and upper bound at once, on the lattice)")
for m in ((0., 1., 3.) if a > .05 else (3.,)):
    w = np.sqrt((2/a*np.sin(kk*a/2))**2 + m*m); gt = np.array([np.sum(bump(t)*np.cos(x*t))/2000 for x in w])
    c = S@prof                                                       # mode amplitudes
    G = w**-.5*c*gt; rows = []
    for T in (4, 6, 10, 15, 20, 30, 45, 60):
        v = G*np.exp(-1j*w*(-T)*-1); out = []
        k = r < T - 2 - 1e-9; Sk = S[k]
        for wt in (np.ones(N), 1 + w):
            # minimise |sqrt(wt) (v + i(w^-1/2 f + i w^1/2 h))|^2 over f, h living in the ball: real part <-> h, imaginary part <-> f
            res = np.zeros(N, complex)
            for part, pw in ((v.real, .5), (v.imag, -.5)):
                M = (Sk*(wt*w**(2*pw)))@Sk.T; rhs = Sk@(wt*w**pw*part)
                x = cho_solve(cho_factor(M + 1e-14*np.trace(M)/len(M)*np.eye(len(M))), rhs); rr = part - w**pw*(Sk.T@x)
                res = res + (rr if pw > 0 else 1j*rr)
            out += [np.sqrt(np.sum(wt*abs(res)**2)/np.sum(wt*abs(G)**2))]
            if wt[0] == 1: sup = np.max(abs(res)/kk)/np.max(abs(G)/kk)
        rows.append((T, *out, sup))
    print(f" m = {m}"); [print(f"   T = {x[0]:3d}: plain {x[1]:.2e}   weighted {x[2]:.2e}   largest at one momentum {x[3]:.2e}", flush=True) for x in rows]
