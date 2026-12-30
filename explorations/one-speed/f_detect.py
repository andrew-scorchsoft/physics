"""D269 breaker. Can H itself show the hidden quarter-turn? Test: for a local operator s,
G(n,x)=<s_0 e^{-nH} s_x> should equal G(x,n). Then add a small ordinary term eps*sum(sigma^x) to H."""
import numpy as np
L = 11; n = 1 << L; s = 1-2*((np.arange(n)[:, None] >> np.arange(L)) & 1)
def T(Kt, Kx):
    V = np.exp(0.5*Kx*(s*np.roll(s, 1, 1)).sum(1)); return V[:, None]*np.exp(Kt*(s@s.T))*V[None, :]
X = np.zeros((n, n)); i = np.arange(n)
for j in range(L): X[i, i ^ (1 << j)] += 1
w, v = np.linalg.eigh(T(.2, .2)); H = -(v*np.log(w))@v.T
for eps in (0, .01, .02):
    e, u = np.linalg.eigh(H+eps*X); e -= e[0]; u0 = u[:, 0]
    A = (u0*s[:, 0])@u
    G = lambda t, x: np.sum(A*np.exp(-e*t)*((u0*s[:, x])@u))
    print("eps", eps, " G(n,x)/G(x,n)-1 for (1,0),(2,0),(2,1):", [f"{G(a,b)/G(b,a)-1:+.1e}" for a, b in ((1, 0), (2, 0), (2, 1))])
