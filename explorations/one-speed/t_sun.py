"""D264 route T. Critical SU(N) exchange chain, H = sum P_{x,x+1} (Sutherland), N states per site.

Exact facts used: ground energy e0 = 1 + (2/N)(psi(1/N) - psi(1)), trace mean 1/N,
speed 2 pi/N, central charge N-1 (N=2 is the Heisenberg chain with J=2).
Thermodynamics of finite rings by random-vector (typicality) sampling and imaginary time.
J_E = i sum [P_{x-1,x}, P_{x,x+1}] is conserved, so chi = <J_E^2>/(L T), and a relativistic
fluid needs chi = v^2 (e+p) = v^2 T s.
Self-test: exact diagonalisation for N=2, L=10 (--test).
"""
import sys
import numpy as np
from scipy.special import digamma


def setup(N, L):
    D = N ** L
    idx = np.arange(D).reshape((N,) * L)
    bonds = [np.swapaxes(idx, x, (x + 1) % L).ravel() for x in range(L)]
    H = lambda v: sum(v[b] for b in bonds)
    # P1 P2 - P2 P1 for neighbouring bonds, as index maps
    f = [bonds[x][bonds[(x + 1) % L]] for x in range(L)]
    g = [bonds[(x + 1) % L][bonds[x]] for x in range(L)]
    J = lambda v: 1j * (sum(v[a] for a in f) - sum(v[a] for a in g))
    return D, H, J


def run(N, L, Ts, samples, seed=1, db=0.1):
    D, H, J = setup(N, L)
    rng = np.random.default_rng(seed)
    betas = 1 / np.array(Ts)
    acc = np.zeros((len(Ts), 3))
    for _ in range(samples):
        v = rng.normal(size=D)
        v /= np.linalg.norm(v)
        b, lognorm = 0.0, 0.0
        for i in np.argsort(betas):
            steps = max(1, int(np.ceil((betas[i] - b) / db)))
            h = (betas[i] - b) / steps / 2          # evolve exp(-beta H/2)
            for _s in range(steps):
                k, term = v.copy(), v
                for m in range(1, 7):
                    term = -h / m * H(term)
                    k = k + term
                n = np.linalg.norm(k)
                lognorm += 2 * np.log(n)
                v = k / n
            b = betas[i]
            z = np.exp(lognorm + b * L * E0(N))     # common shift avoids overflow
            jv = J(v)
            acc[i] += z * np.array([1.0, v @ H(v), np.vdot(jv, jv).real])
    z = acc[:, 0] / samples
    en = acc[:, 1] / acc[:, 0] / L - E0(N)
    p = (np.log(z) + L * np.log(N)) / betas / L     # P = -(f - e0)
    chi = acc[:, 2] / acc[:, 0] / L * betas
    return p, en, chi


def E0(N):
    return 1 + 2 / N * (digamma(1 / N) - digamma(1))


def exact(N, L, Ts):
    D, H, J = setup(N, L)
    I = np.eye(D)
    Hm = np.array([H(I[i]) for i in range(D)])
    Jm = np.array([J(I[i]) for i in range(D)])
    assert abs(Hm @ Jm - Jm @ Hm).max() < 1e-9
    w, U = np.linalg.eigh(Hm)
    j2 = np.einsum('ai,ab,bi->i', U.conj(), Jm @ Jm, U).real
    out = []
    for T in Ts:
        b = np.exp(-(w - L * E0(N)) / T)
        out.append((T * np.log(b.sum()) / L, (b @ w) / b.sum() / L - E0(N), (b @ j2).real / b.sum() / L / abs(T)))
    return np.array(out).T


if __name__ == "__main__":
    if "--test" in sys.argv:
        Ts = [4, 2, 1, .5]
        print("exact   ", np.round(exact(2, 10, Ts), 4).tolist())
        print("sampled ", np.round(run(2, 10, Ts, 400), 4).tolist())
        sys.exit()
    # ring lengths are multiples of N, so that the ground state is a singlet
    fr = [1.0, 0.6619, 0.5, 0.4, 0.3, 0.25, 0.2, 0.15]
    for N, Ls, smp in [(2, (12, 16), (60, 12)), (3, (9, 12), (30, 3)), (4, (8,), (15,))]:
        v, c = 2 * np.pi / N, N - 1
        W, lnq = 1 / N - E0(N), np.log(N)
        print(f"\nN={N}: v={v:.4f} c={c} W={W:.4f}; ceilings in units of v/a: capacity {3*lnq/np.pi/c:.4f},"
              f" energy 2W/ln q {2*W/lnq/v:.4f}")
        for L, sm in zip(Ls, smp):
            Ts = [x * v for x in fr]
            p, e, chi = run(N, L, Ts, sm)
            s = (p + e) / Ts
            print(f" L={L}  Ta/v: " + " ".join(f"{x:7.3f}" for x in fr))
            print("  chi/v^2Ts  " + " ".join(f"{x:7.3f}" for x in chi / v ** 2 / (p + e)))
            print("  p/e        " + " ".join(f"{x:7.3f}" for x in p / e))
            print("  bound p/e  " + " ".join(f"{x:7.3f}" for x in np.array(Ts) * lnq / W - 1))
            print("  s/s_CFT    " + " ".join(f"{x:7.3f}" for x in s / (np.pi * c * np.array(Ts) / 3 / v)))
            print("  s/ln q     " + " ".join(f"{x:7.3f}" for x in s / lnq))
