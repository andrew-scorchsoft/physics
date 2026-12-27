"""Section 1 item 6 and DEAD-ENDS: least noise when hidden noise is tied to the record.  Complex F and C at one momentum, written as
real 2x2 blocks (cosine and sine parts), then matrices.  Also section 5 step 5 and the mean square of phi in section 4.
Run: python shares.py   (about 15 s)"""
import numpy as np
rng = np.random.default_rng(3)
blk = lambda z: np.array([[z.real, -z.imag], [z.imag, z.real]])
def positive(M, F, C, S):
    """Weight of histories T, T' at a fixed record value, S = variance of the hidden noise given the record"""
    a = np.linspace(-1, 1, 5); T = np.array([(u, v) for u in a for v in a]); Fb, G = blk(F), blk(C/M); ph = np.array([.2, -.4])
    av = (T[:, None]+T[None])/2; dl = T[:, None]-T[None]; r = ph-av@Fb.T
    K = np.exp(-(r**2).sum(-1)/2/M-.5*S*(dl**2).sum(-1)+1j*np.einsum('ijk,ijk->ij', dl, ph+r@G.T))
    d = np.sqrt(np.diag(K).real); return np.linalg.eigvalsh(K/np.outer(d, d))[0] > -1e-12
bad = n = 0
for _ in range(1500):
    M = 10**rng.uniform(-.5, .7); F, C = (rng.normal(size=2)@[1, 1j] for _ in range(2)); C *= M
    S = abs(F)**2/4/M+abs((C*F/M).imag); f = rng.choice([.8, 1.2]); n += 1; bad += positive(M, F, C, S*f) != (f > 1)
print(f"1. positivity <=> S >= |F|^2/(4M) + |Im(C F/M)|: {bad} disagreements with explicit matrices in {n}")
M = 10**rng.uniform(-3, 3, 10**6); F, C = (rng.normal(size=(10**6, 2))@[1, 1j] for _ in range(2)); C = C*M
N = M+2*C.real+abs(C)**2/M+abs(F)**2/4/M+abs((C*F/M).imag); k = 1+C/M
print(f"2. one direction, F and C complex: least N/(|1+C/M||F| + |Im(C F/M)|) = {(N/(abs(k*F)+abs((C*F/M).imag))).min():.6f}")
worst = 9e9
def mat(n): A = rng.normal(size=(n, n, 2))@[1, 1j]; return A
for _ in range(20000):
    n = 5; A = mat(n); M = A@A.conj().T*10**rng.uniform(-1, 1)+1e-3*np.eye(n); F, C = mat(n), mat(n)@M
    Mi = np.linalg.inv(M); K = np.eye(n)+C@Mi; g = -C@Mi@F; e, U = np.linalg.eigh((g-g.conj().T)/2j)
    S = F.conj().T@Mi@F/4+(U*abs(e))@U.conj().T; Nn = K@M@K.conj().T+S; v = mat(n)[0]
    worst = min(worst, (v.conj()@Nn@v).real/(abs(v.conj()@K@F@v)+abs((v.conj()@g@v).imag)))
print(f"3. five directions, share operator K = 1 + C/M: least v.N.v/(|v.KF.v| + |Im v.g.v|) = {worst:.4f}")
w = 0
for _ in range(2000):                                          # step 5, from the explicit two-particle vertex, averaged over direction
    s = 4+10**rng.uniform(-2, 2); a = rng.uniform(-2, 2); q2 = s/4-1; tr = 2*q2-1.5*a*s; R0 = tr**2/3; R2 = 4*q2**2*2/3
    r = (4-s)/(4-(1-3*a)*s); F2 = rng.normal(size=2)@[1, 1j]; F0 = -2*r*r*F2
    w = max(w, abs((abs(F2)*R2+abs(F0)*R0-(F2*R2+F0*R0).imag)/(2*abs(F2)*R2)-1))
print(f"4. step 5: rate/(2|F2|R2) - 1 is at most {w:.0e}")
print("   one direction of the pair on its own, tuned: |v.F.v| = |F2 R2 + F0 R0| = 0, so step 5 must average over directions first")
print("5. mean square of phi when M = |F| exp(-(k^2+w^2)), D = |F| exp(+(k^2+w^2))/4, F = 1/p^2, p^2 > 0.01, momenta up to L")
for L in (3, 6, 12, 24):
    kk = np.linspace(1e-3, L, 1500); u = (np.arange(1500)+.5)/1500; kg, ug = np.meshgrid(kk, u); wg = kg*ug
    p2 = kg**2-wg**2; meas = 4*np.pi*kg**2*kg*2/(2*np.pi)**4*(kk[1]-kk[0])/1500*(p2 > .01)
    print(f"   L = {L:2d}: int M = {np.sum(meas/p2*np.exp(-kg**2-wg**2)):.5f}   int |F| = {np.sum(meas/p2):.3f}")
