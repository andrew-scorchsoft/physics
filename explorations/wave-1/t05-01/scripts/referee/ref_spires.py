"""Referee check of the spire pair, the control pair and the partial transpose.
Real-space quadrature only; shares no code with the author. Run: python ref_spires.py (about 20 s)

Spire: eight square blocks each 5 tall, sides below, wide face on top. Body 2 is the
mirror image, wide face down. Both move along the axis by a = 0.02, clear gap 0.02
in the branch where they are closest.
Only thin slabs change when a stack moves by a (less than one block): slab areas s_i^2 - s_{i-1}^2.
"""
import numpy as np
from itertools import product

SIDES = [2, 1.871, 1.732, 1.581, 1.414, 1.225, 1.0, 0.707]
a, gap, step = .02, .02, 5.

def F(z, s): return z*np.arcsinh(z/s) - np.sqrt(s*s + z*z)
def W(s, h): return (F(h + a, s) - 2*F(h, s) + F(h - a, s))/a**2
gx, gw = np.polynomial.legendre.leggauss(24)

def quad(edges):
    e = np.array(sorted(set(edges))); l, r = e[:-1, None], e[1:, None]
    return ((r - l)*gx/2 + (l + r)/2).ravel(), ((r - l)*gw/2).ravel()

cache = {}
def slab(p, q, h):
    """double integral over unit-density slabs (thickness a, squares p and q) of 1/r, centres h apart"""
    key = (min(p, q), max(p, q), round(abs(h), 9))
    if key not in cache:
        p, q, h = key
        cut = [0, (q - p)/2, (q + p)/2]
        grid = [x for x in np.geomspace(1e-7, .5, 26) if x < cut[2]] + list(np.linspace(0, cut[2], 9))
        x, w = quad(cut + grid)
        c = np.minimum(p, (p + q)/2 - x)                     # overlap length of two segments
        R = np.hypot(x[:, None], x[None, :])
        cache[key] = 4*a*a*np.einsum('i,j,ij->', w*c, w*c, W(R, h))
    return cache[key]

def difference(sides):
    """(+1 or -1, side, height) list for mu(shifted up by a) - mu(not shifted), wide end on top"""
    out = [(1, sides[0], a/2)]
    for i, s in enumerate(sides):
        out.append((-1, s, -(i + 1)*step + a/2))
        if i + 1 < len(sides):
            out.append((1, sides[i + 1], -(i + 1)*step + a/2))
    return out

def dot(u, v): return sum(p*q*slab(s, t, z - y) for (p, s, z), (q, t, y) in product(u, v))

if __name__ == "__main__":
    w = difference(SIDES)
    E = dot(w, w)
    # body 1 up is [.., a]; body 2 lowest position starts at a+gap; mirrored slabs fill [a+gap, 2a+gap]
    flip = [(p, s, (2*a + gap) - z) for p, s, z in w]
    same = [(p, s, z + 8*step + a + gap) for p, s, z in w]
    print("sanity: volume gained minus lost =", sum(p*s*s*a for p, s, z in w))
    print("flipped pair    G = %.6f" % (E/abs(dot(w, flip))))
    print("same way up     G = %.6f" % (E/abs(dot(w, same))))
    print("author: 1.306429 and 7.455221")

    # Partial transpose straight from a Lindblad generator, integrated as a matrix exponential.
    from scipy.linalg import expm
    Z = np.diag([1., -1]); I = np.eye(2)
    A, B = np.kron(Z, I)/2, np.kron(I, Z)/2
    def lowest(G, t):               # units: X = 1, dt = G_N dt/hbar;  H = -X A B, D = 1/2 sum K [O,[O,rho]]
        H, E = -A@B, G
        n = np.eye(4)
        com = lambda O: np.kron(O, n) - np.kron(n, O.T)
        L = -1j*com(H) - .5*(E*com(A)@com(A) + E*com(B)@com(B) + com(A)@com(B) + com(B)@com(A))
        rho = (expm(L*t)@np.full(16, .25)).reshape(4, 4)
        return np.linalg.eigvalsh(rho.reshape(2, 2, 2, 2).transpose(0, 3, 2, 1).reshape(4, 4))[0]
    for name, G in (("discs", 1.373183), ("spires", 1.306429), ("limit", 1.0001), ("just above sqrt2", 1.4145)):
        v = [(lowest(G, t), t) for t in np.linspace(.01, 5, 500)]
        print("%-17s G=%.4f lowest eigenvalue %.5f at G_N X t/hbar = %.2f" % ((name, G) + min(v)))
