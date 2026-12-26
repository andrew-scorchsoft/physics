"""Does a bright signal blur an evenly spaced ladder? Two ladders with the same energy levels.

'harmonic': the levels of one oscillator, no hidden states.
'random'  : level n has g0*2^n hidden states (alpha = 4 ln 2 counting) and random couplings.
Both have exactly evenly spaced energies. A steady classical drive shakes the ladder while we
measure the response C(s) = i<[O(t0+s), O(t0)]>, which returns exactly at s = T with no drive.
"""
import csv, os
import numpy as np

T = 2*np.pi
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results")


def harmonic(L=400, nbar=60):
    n = np.arange(L); up = np.sqrt(n[1:])
    O = np.diag(up, 1) + np.diag(up, -1)
    psi = np.zeros(L, complex); psi[nbar] = 1
    return n.astype(float), O, psi


def random_ladder(levels=9, start=5, seed=0):
    rng = np.random.default_rng(seed); g = 2**np.arange(levels); off = np.r_[0, np.cumsum(g)]
    d = off[-1]; M = np.zeros((d, d))
    for k in range(levels):
        for h, w in ((1, 1.0), (2, 0.7), (3, 0.5)):
            if k + h < levels:
                b = w*rng.standard_normal((g[k+h], g[k]))/np.sqrt(g[k+h])
                M[off[k+h]:off[k+h+1], off[k]:off[k+1]] = b
                M[off[k]:off[k+1], off[k+h]:off[k+h+1]] = b.T
    psi = np.zeros(d, complex); v = rng.standard_normal(g[start]) + 1j*rng.standard_normal(g[start])
    psi[off[start]:off[start+1]] = v/np.linalg.norm(v)
    return np.repeat(np.arange(levels), g).astype(float), M, psi


_cache = {}


def EIG(O):
    key = (O.shape[0], float(O.ravel()[:4000].sum()), float(O[-1].sum()))
    if key not in _cache: _cache[key] = np.linalg.eigh(O)
    return _cache[key]


def response(model, F, steps=160, periods=1.25):
    """Split-step evolution of the state and the kicked state. Returns s/T, C(s), quanta moved per T."""
    E, O, psi = model; dt = T/steps
    half = np.exp(-0.5j*E*dt); lam, V = EIG(O); phi = O @ psi; c = []; psi0 = psi.copy()
    def kick(v, x):                       # exp(-i x O) v in the eigenbasis of O
        return V @ (np.exp(-1j*x*lam)*(V.T @ v))
    m = int(steps*periods); disp = 0
    for i in range(m + 1):
        c.append(-2*np.vdot(psi, O @ phi).imag)
        x = F*np.cos((i + 0.5)*dt)*dt
        psi = half*kick(half*psi, x); phi = half*kick(half*phi, x)
        if i == steps - 1: disp = np.sqrt((abs(psi)**2*(E - (abs(psi0)**2*E).sum())**2).sum())
    return np.arange(m + 1)/steps, np.array(c), disp


def summary(make, drives):
    s, c0, _ = response(make(), 0.0); i0 = int(np.argmax(abs(c0[:80]))); out = []
    for F in drives:
        s, c, q = response(make(), F)
        out.append((F, q, c[i0]/c0[i0], c[i0 + 160]/c0[i0], s[i0]))
    return out


def main():
    rows = [("harmonic",) + x for x in summary(harmonic, (0, 0.5, 1.0, 2.0))]
    for sd in (0, 1):
        rows += [(f"random, seed {sd}",) + x for x in summary(lambda: random_ladder(seed=sd), (0, 0.2, 0.5, 1.0, 2.0))]
    with open(os.path.join(OUT, "ladder_blurring.csv"), "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["ladder", "drive", "rms_levels_moved_in_T", "early_response_vs_undriven", "response_at_T_vs_undriven", "s_early_over_T"])
        for r in rows: w.writerow([r[0]] + [f"{v:.4f}" for v in r[1:]])
    return rows


if __name__ == "__main__":
    for r in main(): print(r[0], *(f"{v:9.4f}" for v in r[1:]))
