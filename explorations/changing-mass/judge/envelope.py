# How big is the true wave at a step at rest, against the errors the builder reports?
# Solves 2 d_u d_v G = -mu G with G = 1/2 on the light cone, source and detector at x = 0, wall at x = 0.3 (as in build/runs.sh).
import numpy as np
def wave(taumax, lo, hi, n, x0=0.3):
    L = taumax/np.sqrt(2); h = L/n
    # Goursat scheme: G[i+1,j+1](1+q) = (G[i+1,j]+G[i,j+1])(1-q) - G[i,j](1+q) , q = mu h^2/8, mu at cell centre
    row = np.full(n+1, .5); diag = [.5]
    for i in range(n):
        j = np.arange(n); mu = np.where((j-i)*h/np.sqrt(2) < x0, lo, hi); q = mu*h*h/8
        a = (1-q)/(1+q); new = np.empty(n+1); new[0] = .5
        r = a*row[1:] - row[:-1]
        x = .5
        for k in range(n):
            x = a[k]*x + r[k]; new[k+1] = x
        row = new; diag.append(row[i+1])
    return np.arange(n+1)*h*np.sqrt(2), np.array(diag)
if __name__ == "__main__":
    err = {10: .048, 20: .018, 40: .0031, 60: .0017, 80: .0017}
    X = {10: .126, 20: .041, 40: .010, 60: .0051, 80: .0034}
    for n in (1500, 3000):
        t, g = wave(90, .25, 1., n)
        print("n", n)
        for T in err:
            w = (t > T-6.3) & (t < T+6.3)
            print(T, "G=%.4f" % np.interp(T, t, g), "rms of G within half a slow period: %.4f" % np.sqrt(np.mean(g[w]**2)),
                  "rebuilt error/signal %.2f" % (err[T]/np.sqrt(np.mean(g[w]**2))), "X error/signal %.2f" % (X[T]/np.sqrt(np.mean(g[w]**2))))
