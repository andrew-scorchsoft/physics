"""Checks on the changes made after the final referee (PROOF.md, "What changed after its referee").
 1. Section 4: noise from decoherence has no phi^2 contact term.  With two moving kicks, its pair amplitude is X + 2 m^2 and the
    record's is X, so the difference doesn't depend on the pair's direction and goes when pair spin 0 is removed.
    (The referee's own check, ../referee-final-code/small_checks.py, used kicks with no wavenumber.)
 2. Section 5, step 5: F2 R2 + F0 R0 = 0 in the tuned case, from vertices built as matrices.
 3. DEAD-ENDS: with noise tied to the record, N = M + D + 2c is at least the share |1 + c/M| |F| of the pull, and no more.
Run: OMP_NUM_THREADS=1 python repairs.py   (about 25 s)"""
import numpy as np
m, w, k = 1., 1.3, 1.5; q = np.sqrt(w*w-m*m); eps = 3e-3
def growth(c, contact, T=200., dt=.01):
    """part of the pair amplitude that grows as a*b, for kicks a cos(kz-wt) + b cos(-kz-wt) on a field mode, by evolving it"""
    qv = np.array([q*np.sqrt(1-c*c), 0, q*c]); n = np.arange(-2, 3); om2 = np.array([(qv+[0, 0, j*k])@(qv+[0, 0, j*k])+m*m for j in n])
    def run(a, b):
        u = np.zeros(5, complex); v = u.copy(); u[2], v[2] = 1, -1j*w; out = []
        def acc(u, t):
            P = (a*np.exp(-1j*w*t)+b*np.exp(1j*w*t))/2; Pm = np.conj(P)
            kick = lambda z: np.r_[0, P*z[:-1]]+np.r_[Pm*z[1:], 0]
            f = kick(u); return -om2*u-m*m*(2*f+contact*kick(f))
        t, A = 0., acc(u, 0.)
        for i in range(int(T/dt)):
            v += dt/2*A; u += dt*v; t += dt; A = acc(u, t); v += dt/2*A
            if i % 50 == 0: out.append((t, (u[2]+v[2]/(1j*w))/2*np.exp(-1j*w*t)))
        o = np.array(out); return np.polyfit(o[:, 0].real, o[:, 1], 1)[0]
    return (run(eps, eps)-run(eps, -eps))/2/eps**2*8*w          # should be X up to one phase
print("1. direction   record noise, X      decoherence noise, X + 2 m^2     difference")
for c in (0., .5, .9):
    d1 = k*k+w*w-2*q*k*c; d2 = k*k+w*w+2*q*k*c; X = 4*m**4*(1/d1+1/d2)-2*m*m
    r, d = growth(c, 1), growth(c, 0); ph = d/abs(d)             # X + 2 m^2 > 0 fixes the phase
    print(f"   cos = {c:.1f}   {(r/ph).real:8.4f} ({X:8.4f})   {(d/ph).real:8.4f} ({X+2*m*m:8.4f})   {((d-r)/ph).real:8.4f} (2.0000)")
rng = np.random.default_rng(2); worst = 0
for _ in range(1000):
    s = 4+10**rng.uniform(-2, 2); a = rng.uniform(-2, 2); n = rng.normal(size=3); n /= np.linalg.norm(n)
    V = 2*(s/4-1)*np.outer(n, n)-a/2*s*np.eye(3); t = np.trace(V); R2, R0 = np.sum(V*V)-t*t/3, t*t/3
    r = (4-s)/(4-(1-3*a)*s); worst = max(worst, abs(R2-2*r*r*R0)/R2)
print(f"2. tuned case: largest |F2 R2 + F0 R0|/|F2 R2| in 1000 cases: {worst:.0e}")
M = 10**rng.uniform(-2, 3, 200000); c = rng.normal(size=200000)*M; F = 1.; D = c*c/M+F*F/4/M      # least D that positivity allows
print(f"3. correlated noise: least N/(|1+c/M| |F|) = {np.min((M+D+2*c)/np.abs(1+c/M)):.4f} (must be >= 1)")
