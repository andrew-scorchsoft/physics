"""Classical field that follows the AVERAGE of quantum matter: quiet, causal, and it pulls.

Toy: a wave field f on a ring, f'' = f_xx - mu^2 f + g sum_a <x_a> delta_a, and two quantum
oscillators, H_a = p^2/2 + W^2 x^2/2 - g x f(site a).  All states here stay Gaussian, so the
averages and spreads are the whole story.  Compare with a linear theory of the same force in
which the field is a noisy record (white force noise of strength D on each oscillator).
"""
import numpy as np
N, dx, dt, mu, W, g = 200, .25, .01, .3, 1., .25
ia, ib = 80, 100                                      # distance 5 = 20 cells
def run(kick, T=60., D=0.):
    f = np.zeros(N); v = np.zeros(N); X = np.zeros(2); P = np.array([kick, 0.])
    V = np.array([[.5/W, 0], [0, .5*W]]); A = np.array([[0, 1], [-W*W, 0]]); hist = []
    site = [ia, ib]
    def acc():
        a = (np.roll(f, 1)+np.roll(f, -1)-2*f)/dx**2 - mu**2*f
        for j, i in enumerate(site): a[i] += g*X[j]/dx
        return a
    def energy():
        fx = (np.roll(f, -1)-f)/dx
        return (.5*np.sum(v**2+fx**2+mu**2*f**2)*dx + .5*np.sum(P**2+W*W*X**2)
                - g*sum(X[j]*f[i] for j, i in enumerate(site)) + (V[1, 1]+W*W*V[0, 0]))
    for n in range(int(T/dt)):
        hist.append((n*dt, X[1], energy()))
        v += .5*dt*acc(); P += .5*dt*(-W*W*X + g*f[site])
        f += dt*v; X += dt*P
        v += .5*dt*acc(); P += .5*dt*(-W*W*X + g*f[site])
        R = np.array([[np.cos(W*dt), np.sin(W*dt)/W], [-W*np.sin(W*dt), np.cos(W*dt)]])
        V = R@V@R.T; V[1, 1] += D*dt
    return np.array(hist), V
h0, V0 = run(0.); h1, V1 = run(1.); h2, V2 = run(0., D=.01)
print("left alone:  energy change", h0[-1, 2]-h0[0, 2], " spread stays", np.diag(V0))
print("one kicked:  other oscillator moves by up to", abs(h1[:, 1]).max(),
      "; before light arrives (t<4):", abs(h1[h1[:, 0] < 4, 1]).max())
print("             total energy drift", abs(h1[:, 2]-h1[0, 2]).max(), " spread stays", np.diag(V1))
print("noisy record: energy gained by the vacuum", h2[-1, 2]-h2[0, 2]+0, "(D T = %.2f for two)" % (.01*60))
# lowest normal mode must be positive: total energy is bounded below, so nothing can be drawn out
K = np.zeros((N+2, N+2)); i = np.arange(N)
K[i, i] = 2/dx**2+mu**2; K[i, (i+1) % N] = K[(i+1) % N, i] = -1/dx**2
for j, s in enumerate((ia, ib)): K[N+j, N+j] = W*W; K[N+j, s] = K[s, N+j] = -g/np.sqrt(dx)
print("lowest stiffness of field + averages:", np.linalg.eigvalsh(K)[0], "(>0: vacuum is the lowest state)")
# not linear in the state: a 50/50 mixture of pushes +d and -d, and the vacuum, give the same field
print("not computed, true by construction: an equal mix of pushes +d and -d gives field 0, like the vacuum; a linear record would read +F or -F")
