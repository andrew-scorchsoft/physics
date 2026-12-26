"""Independent attack on T04-01, written before reading the author's proof.

Setting: x = p^2, G(x) = c + sum/int rho(s)/(x+s), f = 1/G,
P(sigma) = int_0^inf x^(d/2-1) exp(-sigma f) dx,  ds = 2 sigma <f>.
1. Random positive measures (gap, no gap, no pole, any weight): look for ds < d.
2. Controls that must break it: a ghost, and a contact term.
3. Slow-growth edge case where the trace converges only above a critical scale.
"""
import numpy as np
rng = np.random.default_rng(41)
u = np.linspace(-60, 60, 24001)   # u = log x
x = np.exp(u)

def ds(f, d, sig):
    e = d/2*u - sig*f
    if np.argmax(e) == 0 or np.argmax(e) == len(u)-1 or e[-1] > e.max()-40:
        return np.nan             # trace not converged on the grid
    w = np.exp(e - e.max())
    return 2*sig*(w*f).sum()/w.sum()

def G(rho, s):
    return sum(r/(x+m) for r, m in zip(rho, s))

worst = 9e9; n = 0; worst_sub = 9e9
for t in range(1500):
    k = rng.integers(1, 7)
    s = 10**rng.uniform(-6, 6, k)
    if rng.random() < .4: s[0] = 0
    r = 10**rng.uniform(-5, 5, k)
    f = 1/G(r, s)
    d = rng.uniform(.3, 11)
    for sig in 10**rng.uniform(-6, 6, 3):
        v = ds(f, d, sig)
        if np.isfinite(v): worst = min(worst, v-d); n += 1
        if s.min() > 0:           # rival convention: remove the gap first
            # f - f0 written without the subtraction, which loses digits
            G0 = sum(r/s); v = ds(sum(a*x/(m*(x+m)) for a, m in zip(r, s))*f/G0, d, sig)
            if np.isfinite(v): worst_sub = min(worst_sub, v-d)
print("trials", n, "min(ds-d) %.2e" % worst, " gap-subtracted %.2e" % worst_sub)

print("ghost control, G=1/x-1/(x+1), d=4:", [round(ds(x*(x+1), 4, q), 3) for q in (1e4, 1, 1e-4)])
print("free, weight 7.3, d=4:", round(ds(x/7.3, 4, .2), 6))
print("contact term c>0 (f bounded), trace converges?", np.isfinite(ds(1/(1/x+.1), 4, 1)))
print("f=log(1+x), d=4, critical sigma 2:", [(q, round(ds(np.log1p(x), 4, q), 3)) for q in (1.5, 3, 5, 50)])
print("scale-invariant field, G=x^(D-d/2), d=4, D=1.5: %.4f, formula 2d/(d-2D) = 8"
      % ds(x**.5, 4, 1))
# "G falling no faster than 1/ln x" does NOT make the trace diverge at every scale:
print("G=1/(3 ln(1+x)), d=4: diverges at s=0.5, but s=1 gives %.3f (exact 9)" % ds(3*np.log1p(x), 4, 1))
# Theorem 4 on a closed space: kappa = inf d_0(t) is 0, so the bound says nothing.
lam = np.arange(-400, 401)**2.
for t in (1e-3, 1., 10.):
    e = np.exp(-t*lam); print("circle, bare geometry, t=%g: d_0 = %.4f" % (t, 2*t*(lam*e).sum()/e.sum()))
