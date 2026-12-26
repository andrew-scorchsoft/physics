"""What quantised transverse waves do on their own (linear theory, c = 1).
Source: a small body whose quadrupole Q jumps at t=0. In Fourier space, for t>0:
  tidal field from transverse-traceless waves  -1/2 h''_TT = 4 pi G k^2 (Lambda Q) cos kt
  tidal field from the Newtonian constraint    Phi_,ij     = -2 pi G k_i k_j (k.Q.k)/k^2
The only non-local pieces are k_i k_j k_a k_b Q_ab / k^2 times 2 pi G (cos kt - 1); everything else in
Lambda Q is a polynomial in k times cos kt, so it lives on the light cone r = t.
So we need I(r,t) = FT[cos(kt)/k^2]: 1/(4 pi r) outside the cone, 0 inside."""
import sympy as sp, mpmath as mp
k=sp.symbols('k1:4',real=True); K2=sum(x*x for x in k)
Q=sp.Matrix(3,3,lambda i,j: sp.Symbol('Q%d%d'%(min(i,j),max(i,j))))
P=sp.eye(3)-sp.Matrix(3,3,lambda i,j:k[i]*k[j])/K2
LQ=P*Q*P-P*(P*Q).trace()/2
kQk=sum(k[i]*k[j]*Q[i,j] for i in range(3) for j in range(3))
rest=sp.Matrix(3,3,lambda i,j: sp.cancel(sp.together(4*K2*LQ[i,j]-2*k[i]*k[j]*kQk/K2)))
print("remainder is polynomial in k:",all(sp.denom(sp.together(e)).free_symbols.isdisjoint(k) for e in rest))
mp.mp.dps=20
def I(r,t,eps):   # (1/2 pi^2 r) int dk sin(kr)cos(kt)/k exp(-eps k)
    return mp.quad(lambda x: mp.sin(x*r)*mp.cos(x*t)/x*mp.exp(-eps*x),mp.linspace(0,60/eps,1500))/(2*mp.pi**2*r)
for r,t in((1,.3),(1,.8),(1,1.3),(1,2.5)):
    print(f"r={r} t={t}: 4 pi r I = {float(4*mp.pi*r*I(r,t,mp.mpf('0.02'))):.4f}   expected {1 if r>t else 0}")
print("Outside the cone the waves carry MINUS the Newtonian tide of Q, as an operator.")
# Bob's coherence if the Newtonian part follows <Q> instead of Q. Alice picks, at spacelike distance,
# either Q = +q or -q with a coin (well, a superposition) or Q = 0. Both have <Q>=0.
import math
print('Illustration only (the phase size is put in by hand):')
for phi in (0,.5,1.,math.pi/2):
    print(f"phase from the tail {phi:.2f}: Bob's visibility with Q=0: 1.000, with Q=+-q superposed: {abs(math.cos(phi)):.3f}")
