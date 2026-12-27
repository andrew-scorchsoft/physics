"""Extra drag doesn't help (PROOF.md Lemma 1): one channel, where the bound can be reached. A few seconds.
Written by the referee, copied unchanged from rest-frame/referee-code/friction_scalar.py."""
import numpy as np
r = np.random.default_rng(5); n = 400000
chi = r.normal(size=n)+1j*r.normal(size=n); M = np.abs(chi)/2*np.exp(r.normal(size=n)); g = r.normal(size=n)   # g = Im of any extra direct force
D = np.abs(chi)**2/(4*M)+np.abs(g)                     # least D that complete positivity allows
K = M+D-chi.imag-g                                     # what the vacuum absorbs at forward p
print("min of [K-(|chi|-Im chi)]/|chi| = %.2e" % np.min((K-(np.abs(chi)-chi.imag))/np.abs(chi)))
# check of the positivity condition itself: 2x2 blocks of the kernel exponent over (T, T') sets, given the record
bad = 0
for _ in range(3000):
    c, m, gg, d = r.normal()+1j*r.normal(), np.exp(r.normal()), r.normal(), np.exp(r.normal())
    # frequency +-p quadrature sources: exponent cross form a^* C a' with C = d - |c|^2/4m -+ gg
    ok = d >= abs(c)**2/4/m+abs(gg)
    z = r.normal(size=(8, 2))@np.array([1, 1j]); eps = .05
    C = d-abs(c)**2/4/m; A = lambda s: C+s*gg
    T = z*eps; E = np.array([[A(1)*T[i]*np.conj(T[j])+A(-1)*np.conj(T[i])*T[j] for j in range(8)] for i in range(8)])
    ev = np.linalg.eigvalsh(np.exp(E)).min()           # local factors in T and T' don't matter
    bad += (ev < -1e-9) == ok
print("positivity condition disagrees with explicit matrices in", bad, "of 3000 cases")
