"""Definition 1 with actual points: rho = 1, grow the ball until its diamond holds exactly N points, read off the edge area.
Then the same with a jittered lattice (one random point per unit cell), D = 4. Also exact Gamma-law numbers."""
import numpy as np
from math import pi, gamma, sqrt
from scipy.special import gammaln
rng = np.random.default_rng(5)
B = lambda d: pi**(d/2)/gamma(d/2+1)
cV = lambda D: 2*B(D-1)/D            # V = cV R^D
cA = lambda D: (D-1)*B(D-1)          # A = cA R^(D-2)
def exact(D, N):                     # V ~ Gamma(N,1)
    s = (D-2)/D
    m1 = np.exp(gammaln(N+s)-gammaln(N)); m2 = np.exp(gammaln(N+2*s)-gammaln(N))
    return cA(D)/cV(D)**s*sqrt(max(m2-m1*m1, 0))
def grow(D, N, reps):
    """Poisson points in a box big enough for the diamond; N-th smallest |t|+r is the radius."""
    Rm = ((N+8*sqrt(N)+20)/cV(D))**(1/D); out = []
    for _ in range(reps):
        n = rng.poisson((2*Rm)**D); x = rng.uniform(-Rm, Rm, (n, D))
        h = np.abs(x[:, 0])+np.sqrt((x[:, 1:]**2).sum(1)); out.append(np.partition(h, N-1)[N-1])
    return np.array(out)
print("Poisson, fixed N.  D N reps  sd(A) sim  sd(A) exact  leading formula")
for D, Ns, reps in ((2, (100, 1000), 500), (3, (100, 1000, 10000, 40000), 600), (4, (100, 1000, 10000, 100000), 300)):
    for N in Ns:
        r = grow(D, N, reps); R = (N/cV(D))**(1/D)
        lead = (D-2)/D*cA(D)/sqrt(cV(D))*R**(D/2-2)
        print(D, N, reps, "%.3f +- %.3f"%(np.std(cA(D)*r**(D-2)), np.std(cA(D)*r**(D-2))/sqrt(2*reps)), "%.3f"%(exact(D, N) if N<30000 else lead), "%.3f"%lead)
print("sqrt(6 pi) =", sqrt(6*pi))
print("\nJittered lattice, D = 4, fixed N.  N reps sd(A), Poisson value 4.34")
for N in (100, 1000, 10000, 60000):
    R0 = (N/cV(4))**.25; L = int(np.ceil(R0*1.12+1.5)); g = np.arange(-L, L); reps = 200; out = []
    cell = np.stack(np.meshgrid(g, g, g, g, indexing="ij"), -1).reshape(-1, 4).astype(float)
    a = np.abs(cell+.5); cell = cell[a[:, 0]+np.sqrt((a[:, 1:]**2).sum(1)) < R0*1.12+3]
    for _ in range(reps):
        x = cell+rng.random(cell.shape)-rng.random(4)      # random origin as well
        h = np.abs(x[:, 0])+np.sqrt((x[:, 1:]**2).sum(1)); out.append(np.partition(h, N-1)[N-1])
    A = cA(4)*np.array(out)**2
    print(N, reps, "R=%.2f  sd(A) = %.3f +- %.3f"%(R0, A.std(), A.std()/sqrt(2*reps)))
