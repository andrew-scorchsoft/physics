"""How noisy must a classical record be, if it is to respond to matter?

This doesn't use the proof. It uses only the uncertainty principle, in time.

One Fourier mode k of a linear matter field is sampled at times 0..N-1.
Matter has spectrum S(E) for E > 0 only, so it is in its ground state.
z is a classical variable (it commutes with itself at all times), with
[z_t, phi_s] = i R(t-s), and R(t-s) = 0 unless s < t. That is assumption 2.
The joint second-moment matrix must be positive. Minimising over every allowed
real correlation between z and phi gives the smallest possible total noise:
    Tr <z z>  >=  (1/4) Tr[ R A^{-1} R^T ],     A = Re <phi phi>.
If z can respond, this grows like N (steady noise). If it can't, it explodes.
"""
import mpmath as mp
mp.mp.dps = 130

def flat(E0):                       # S = 1 for E0 < E < pi (pi = sampling limit)
    return lambda n: mp.pi - E0 if n == 0 else -mp.sin(E0*n)/n
def ohmic(n):                       # S = E for 0 < E < pi: gapless medium
    return mp.pi**2/2 if n == 0 else (mp.mpf(-1)**n - 1)/mp.mpf(n)**2

r = [mp.mpf(0)] + [n*mp.e**(-mp.mpf(n)/2) for n in range(1, 400)]
r0 = [r[0]] + [r[n] - sum(r)*(mp.e-1)*mp.e**(-n) for n in range(1, 400)]   # same, but zero at E = 0

def noise(a, resp, N):
    A = mp.matrix(N, N); R = mp.matrix(N, N)
    v = [a(n) for n in range(N)]
    for i in range(N):
        for j in range(N):
            A[i, j] = v[abs(i-j)]
            if j < i: R[i, j] = resp[i-j]
    L = mp.cholesky(A)
    s = mp.mpf(0)                   # Tr R A^-1 R^T = || L^-1 R^T ||^2
    for c in range(N):
        y = []
        for i in range(N):
            q = R[c, i] - sum((L[i, m]*y[m] for m in range(i)), mp.mpf(0))
            y.append(q/L[i, i])
        s += sum(x*x for x in y)
    return s/4/N

Ns = [8, 16, 32, 64, 96]
print("smallest possible noise in z per time step, for a window of N steps")
print("%-34s" % "matter at this k" + "".join("%11d" % n for n in Ns) + "   growth/step  theory")
for name, a, resp, E0 in [
    ("light-cone spectrum, |k|=1.0", flat(mp.mpf(1)), r, 1.0),
    ("slow medium, E>=0.3|k|", flat(mp.mpf('0.3')), r, 0.3),
    ("slow medium, E>=0.1|k|", flat(mp.mpf('0.1')), r, 0.1),
    ("gapless at this k, flat", flat(mp.mpf(0)), r, 0.0),
    ("gapless at this k, S=E", ohmic, r0, 0.0)]:
    v = [noise(a, resp, n) for n in Ns]
    slope = mp.log(v[-1]/v[-2])/(Ns[-1]-Ns[-2])
    th = 2*mp.log((1+mp.sin(E0/2))/mp.cos(E0/2))     # Green's function of the gap
    print("%-34s" % name + "".join("%11s" % mp.nstr(x, 3) for x in v)
          + "%12s %9s" % (mp.nstr(slope, 3), mp.nstr(th, 3)))
