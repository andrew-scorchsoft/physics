"""Two oscillators, passive exchange F, heating G_i, damping A_i (rates). When can a short step not entangle?
Test A: partial-transpose condition on the generator (exact, Gaussian).
Test B: evolve many squeezed product inputs for a short time and look for a negative partial transpose.
Expected threshold: G_a A_b >= F^2 and G_b A_a >= F^2."""
import numpy as np
rng = np.random.default_rng(1)
Om = np.kron(np.eye(2), [[0, 1], [-1, 0]])
T = np.diag([1, 1, 1, -1.])                      # partial transpose of b

def gen(F, Ga, Aa, Gb, Ab):
    # quadratures (xa,pa,xb,pb), vacuum covariance 1/2.  H = F(a^dag b + h.c.) = F(xa xb + pa pb)
    H = F * np.kron([[0, 1], [1, 0]], np.eye(2))
    W = Om @ H - 0.5 * np.kron(np.diag([Aa - Ga, Ab - Gb]), np.eye(2))
    D = 0.5 * np.kron(np.diag([Aa + Ga, Ab + Gb]), np.eye(2))
    return W, D

def ok_pt(W, D):                                 # generator stays positive after transposing b, in and out
    O = T @ Om @ T
    M = D - 0.5j * (W @ O + O @ W.T)
    return np.linalg.eigvalsh(M).min()

def worst_state(W, D, dt=1e-4, n=4000):
    worst = 1
    X = np.eye(4) + W * dt
    for _ in range(n):
        S = np.zeros((4, 4))
        r = rng.uniform(0, 4, 2); r = r if rng.random() < .5 else np.repeat(r[:1], 2)
        th = rng.uniform(0, np.pi)
        for k, t in enumerate((th, rng.choice([-th, np.pi - th, th, np.pi/2 - th, th + np.pi/2]))):
            R = np.array([[np.cos(t), -np.sin(t)], [np.sin(t), np.cos(t)]])
            S[2*k:2*k+2, 2*k:2*k+2] = R @ np.diag([np.exp(2*r[k]), np.exp(-2*r[k])]) @ R.T / 2
        S = X @ S @ X.T + D * dt
        worst = min(worst, np.linalg.eigvalsh(S + 0.5j * T @ Om @ T).min() / dt)
    return worst

if __name__ == "__main__":
    bad = 0
    for _ in range(20000):
        F, Ga, Aa, Gb, Ab = rng.uniform(0, 2, 5)
        want = Ga * Ab >= F*F and Gb * Aa >= F*F
        bad += want != (ok_pt(*gen(F, Ga, Aa, Gb, Ab)) >= 0)
    print("random settings where the formula and the exact condition disagree:", bad, "of 20000")
    for A in (1., 4., 16.):
        for f in (0.8, 1.3):
            G = f / A
            print(f"F=1 damping A={A:4} heating G={G:.4f} G*A={f}: generator min {ok_pt(*gen(1,G,A,G,A)):+.4f}, worst squeezed input {worst_state(*gen(1,G,A,G,A)):+.4f}")
