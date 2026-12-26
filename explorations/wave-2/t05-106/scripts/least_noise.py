"""Second method, independent of blind sources (about half a minute).

At one wavenumber (k = 1, helicity 2) take decoherence D = the sum of the invariant kernels of
the graviton and 97 massive spin-2 fields, sampled over both halves of de Sitter space.
The least noise that allows a response g is M = g.(1/D).g/4. Regularise D by eps and watch:
  allowed response:   M settles down as eps -> 0
  forbidden response: M grows without limit, about like 1/eps
"""
import mpmath as mp
import numpy as np

mp.mp.dps = 20
pos = np.exp(np.linspace(np.log(0.03), np.log(25), 260))
eta = np.concatenate([-pos[::-1], pos])
wt = np.sqrt(np.abs(eta)*np.log(pos[1]/pos[0]))          # turns sums into integrals d eta


def wave(nu, e):
    """Invariant-vacuum wave, continued below eta = 0 to the expanding half."""
    z = mp.mpc(0, 1)*mp.mpf(e)
    if e < 0:                                              # reach -i|eta| x e^{...} from below
        w = mp.mpc(0, -1)*abs(mp.mpf(e))                   # K(z e^{+i pi}) from K and I at |arg| = pi/2
        # path eta -> |eta| e^{-i pi}: i eta goes from +i|eta| through |eta| to -i|eta|
        return (mp.exp(-0.5j*mp.pi)*mp.sqrt(abs(mp.mpf(e))))**3*mp.besselk(1j*nu, w)
    return mp.sqrt(mp.mpf(e))**3*mp.besselk(1j*nu, z)


rows = []
for nu in np.linspace(0, 12, 97):
    u = np.array([complex(wave(nu, float(e))) for e in eta])*wt
    u *= 1 + nu**2                                         # power-law weight: heavy fields included
    rows += [u.real, u.imag]
g = (1+1j*eta)*np.exp(-1j*eta)
rows += [(g*wt).real, (g*wt).imag]
A = np.array(rows)                                          # D = A^T A
U, s, Vt = np.linalg.svd(A, full_matrices=False)


def least_noise(resp, eps):
    c = Vt @ (resp*wt)
    rest = np.sum((resp*wt)**2) - np.sum(c**2)
    return (np.sum(c**2/(s**2+eps)) + max(rest, 0)/eps)/4


e1 = 2.0
G1 = (1+1j*e1)*np.exp(-1j*e1)
ret = np.where((eta > 0) & (eta < e1), np.imag(G1*np.conj(g)), 0.0)
bump = lambda c, w: np.exp(-((eta-c)/w)**2)
smooth = np.where((eta > 0.2) & (eta < 3), np.exp(-1/np.clip((eta-.2)*(3-eta), 1e-9, None)), 0)
cases = {
    "kernel as response (not causal, allowed)": np.real(np.conj(G1)*g),
    "commutator, both halves (not causal, allowed)": np.imag(np.conj(G1)*g),
    "Einstein's retarded response": ret,
    "smooth causal bump": smooth,
    "same bump, times cos(6 eta)": smooth*np.cos(6*eta),
}
print("least noise needed, for eps = 1e-2, 1e-4, 1e-6, 1e-8")
bad = 0
for name, r in cases.items():
    v = [least_noise(r, e) for e in (1e-2, 1e-4, 1e-6, 1e-8)]
    growth = v[-1]/v[-2]
    allowed = "allowed)" in name
    ok = growth < 1.5 if allowed else growth > 20
    bad += not ok
    print(("PASS  " if ok else "FAIL  ") + f"{name:48s}" + " ".join(f"{x:9.2e}" for x in v))
print("All checks passed." if not bad else f"{bad} failed")
raise SystemExit(bool(bad))
