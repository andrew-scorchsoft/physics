"""The counterexample: rare, violent flashes that act on both species at once.

Species 2, one pair packet: levels |0> (no pair), |1> (one pair).
Species 1: two particle modes a, b. A pair is destroyed by X = ab.
Each kick is ONE product operator on both species:
    J_th = m^(-1/2) |0><v_th|  x  S(th),   v_th = (d, e^{i th}),  th = 2 pi j/m
    plus the leftover   sqrt(1-d^2) |0><0| x 1.
S(th) squeezes modes a and b, so <ab> = x e^{-i th} from the vacuum, with x = R/d.
So the average response is R for every d, but the average number made from the vacuum is d^2 n(x).
"""
import numpy as np

def exact(d, R, N, m=3):
    a1 = np.diag(np.sqrt(np.arange(1, N)), 1); I = np.eye(N)
    a, b = np.kron(a1, I), np.kron(I, a1); X = a@b
    x = R/d; s = .5*np.arcsinh(2*x)                             # sinh s cosh s = x
    J = []; e = np.eye(2)
    for j in range(m):
        th = 2*np.pi*j/m; v = np.array([d, np.exp(1j*th)])
        # two-mode squeezed vacuum written directly: only S|vac> matters here
        psi = np.zeros(N*N, complex)
        for n in range(N): psi[n*N+n] = (np.tanh(s)*np.exp(1j*th))**n/np.cosh(s)
        J.append((np.outer(e[0], v.conj())/np.sqrt(m), psi))
    vac = np.zeros(N*N); vac[0] = 1
    J.append((np.sqrt(1-d*d)*np.outer(e[0], e[0]), vac))
    assert np.allclose(sum(M.conj().T@M for M, _ in J), np.eye(2))
    Es = lambda O: sum(M.conj().T@M*(p.conj()@(O@p)) for M, p in J)
    na = a.T@a
    return Es(X), Es(na).real, Es(X.T@X).real

mu = lambda r, h: (np.sqrt((1+h)**2 + 4*r*r) - (1+h))/2        # S = 1

print("Small system, exact (Fock space cut at 60 a mode). R = 0.1")
print("   d      response   vacuum->pair |<0|Es(X)|1>|   glow <n>   <X+X>    heat with matter   bound R^2/(1+heat)   bound with excess heat, eq (5)")
for d in (1., .5, .2, .1, .05):
    r, n, xx = exact(d, .1, 60)
    print(f" {d:5.2f}   {abs(r[0,1]):.6f}   (other entry {abs(r[1,0]):.1e})   {n[0,0]:.6f}   {xx[0,0]:.6f}   {n[1,1]:.4f}   {.01/(1+n[1,1]):.6f}               {mu(.1, n[1,1]-n[0,0]):.6f}")

print("\nPackets at boost g, about g^3 cells per unit volume in each doubling of g, d = 0.5/g^5. Closed form: n = (sqrt(1+4x^2)-1)/2, <X+X> = n(2n+1)")
print("   boost    response    glow <n>    <X+X>     glow x cells(g^3)")
for g in (1, 2, 4, 8, 16, 32):
    d = .5/g**5; x = .1/d; n = (np.sqrt(1+4*x*x)-1)/2
    print(f"  {g:4d}    {d*x:.3f}      {d*d*n:.3e}   {d*d*n*(2*n+1):.4f}    {d*d*n*g**3:.3e}")
print("  The last column falls, so the number made is finite; energy per shell carries one more power of g, falls as 1/g, and adds up too.")
print("  <X+X> never falls below R^2 = 0.01: the exact inequality holds. The price is the heat x n in matter, which grows as g^5.")
print("\nIf species 1 is made of fermions, n <= 1 a mode, so x <= 1/2, d >= 2R and the glow can't be hidden:")
for d in (.2, .3, .5, 1.):
    x = .1/d; n = (1-np.sqrt(max(0, 1-4*x*x)))/2
    print(f"  d={d:.2f}  x={x:.3f}  glow {d*d*n:.4f}  >= R^2 = 0.0100")

print("\nThe two species' own pair amplitudes (drag), same kicks, exact operators, cut at 14 a mode:")
from scipy.linalg import expm
N, m, R = 14, 3, .02
a1 = np.diag(np.sqrt(np.arange(1, N)), 1); a, b = np.kron(a1, np.eye(N)), np.kron(np.eye(N), a1)
for d in (1., .5, .2, .1):
    s = .5*np.arcsinh(2*R/d); own1 = np.zeros((N*N, N*N), complex); own2 = 0
    for j in range(m):
        th = 2*np.pi*j/m; e = np.exp(1j*th); S = expm(s*(e*a.T@b.T - e.conjugate()*a@b)); v0, v1 = d, e
        own1 += d*d/m*(S.conj().T@a@b@S)                         # species 2 in its vacuum
    own1 += (1-d*d)*a@b
    k = N+1                                                     # state |1,1>
    print(f"  d={d:.2f}: species 1 keeps {own1[0,k].real:.6f} of its amplitude (1 + glow = {1+d*d*np.sinh(s)**2:.6f}); species 2 keeps 0, whatever d")
