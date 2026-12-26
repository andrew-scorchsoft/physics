"""Does the double-commutator term shake a body, and can the field's own noise or feedback cancel it?
Two bodies, hbar = m = 1. Each loses coherence at rate lam*(dx)^2, the field reads each position with the
matching noise, and pushes the other body with strength g (the measurement form of the saturated theory).
Conditional means follow stochastic paths; the spread within a path follows the Riccati equations."""
import numpy as np
rng = np.random.default_rng(1)
def run(lam, g, n=40000, dt=1e-3, steps=1000):
    b = np.sqrt(8*lam); V, C, P = 1., 0., .25          # minimum-uncertainty start
    x = np.zeros((2, n)); p = np.zeros((2, n)); r = []
    var0 = np.array([2*P, V])
    for i in range(steps):
        dW = rng.standard_normal((2, n))*np.sqrt(dt)
        rec = x*dt + dW/b                               # what the classical field learns
        x, p = x+p*dt+b*V*dW, p+b*C*dW-g*rec[::-1]
        V, C, P = V+(2*C-b*b*V*V)*dt, C+(P-b*b*V*C)*dt, P+(2*lam-b*b*C*C)*dt
    d = p[0]-p[1]
    return (d.var()+2*P-var0[0])/(steps*dt)
print("growth of <(p1-p2)^2> per unit time; g = pull, lam = loss (quieter field = larger lam)")
for lam, g in ((.125, 0.), (.5, 0.), (2., 0.), (.05, .2), (.5, .2), (2., .2)):
    # exact second moments of the averaged master equation, d = p1-p2, y = x1-x2: y'=d, d'=+g y + noise
    q = 2*(2*lam+g*g/(8*lam)); Y, Z, D = 2., 0., .5; dt = 1e-4
    for _ in range(10000): Y, Z, D = Y+2*Z*dt, Z+(D+g*Y)*dt, D+(2*g*Z+q)*dt
    print("  lam=%.3f g=%.1f  simulated %.3f   master equation %.3f   recoil part 4 lam = %.3f  field-noise part %.3f" %
          (lam, g, run(lam, g), D-.5, 4*lam, g*g/(4*lam)))
print("\nPositivity at one k: [[2 N D, R],[R, 2 loss]] type block. Smallest eigenvalue for loss = f R^2/N:")
for f in (.5, .99, 1., 2.):
    print("  f=%.2f" % f, ["%.3f" % np.linalg.eigvalsh([[N, R], [R, f*R*R/N]])[0] for R, N in ((1, 1), (.3, .3), (.3, .01), (-.3, .3))])
print("so R^2/N is the least loss allowed, for either sign of R.")
