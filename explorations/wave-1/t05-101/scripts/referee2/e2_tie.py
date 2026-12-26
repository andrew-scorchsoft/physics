"""Referee 2, Theorem E: solve the exact tie at 50 digits for many s and look at every mode."""
import mpmath as mp
mp.mp.dps = 50


def gen(t, q):
    L = mp.matrix([[1, q, 1], [q, -mp.mpf(4) / 3, 0], [1, 0, 0]])
    H = mp.diag([0, 0, 1])
    K = -1j * H - t * (L * L) / 2          # drho = K rho + rho K^dagger + t L rho L
    Kc = K.H
    G = mp.zeros(9)
    for a in range(3):
        for b in range(3):
            for c in range(3):
                for d in range(3):
                    G[3 * a + b, 3 * c + d] = K[a, c] * (b == d) + (a == c) * Kc[d, b] + t * L[a, c] * L[d, b]
    return G


def modes(t, q):
    w = list(mp.eig(gen(t, q), left=False, right=False))
    tick = sorted([x for x in w if abs(x + 1j) < 0.5], key=lambda x: x.real)
    zero = sorted([x for x in w if abs(x) < 0.5], key=lambda x: -x.real)
    return tick, zero


q0 = mp.sqrt(mp.mpf(17) / 45)
if __name__ != "__main__":
    TS = []
else:
    TS = ["1e-6", "1e-4", "1e-3", "0.002", "0.003", "0.004", "0.006", "0.01", "0.03", "0.05", "0.1", "0.15"]
    print("s^2       (q-q0)/s^2   e/s^4       (e-2.7s^4)/s^6  rates/s^2          ratios to sqrt(2e)   largest zero-mode |freq|")
for t in TS:
    t = mp.mpf(t)

    def gap(q):
        a = modes(t, q)[0]
        return (a[0].imag - a[1].imag) / t ** 2
    try:
        q = mp.findroot(gap, (q0, q0 + t), solver="secant", tol=1e-30)
    except Exception as ex:
        print(mp.nstr(t, 4), "no tie found near q0:", str(ex)[:60].replace("\n", " "))
        continue
    tick, zero = modes(t, q)
    e = 1 + tick[0].imag
    lim = mp.sqrt(2 * e)
    n = lambda x, k=6: mp.nstr(x, k)
    print(n(t, 3).ljust(9), n((q - q0) / t).ljust(12), n(e / t ** 2, 8).ljust(11), n((e - 2.7 * t ** 2) / t ** 3).ljust(15),
          n(-tick[1].real / t), n(-tick[0].real / t), "  ", n(-tick[1].real / lim, 5), n(-tick[0].real / lim, 5),
          "   ", n(max(abs(z.imag) for z in zero), 3), "  zero rates/s^2:", [n(-z.real / t, 5) for z in zero])
