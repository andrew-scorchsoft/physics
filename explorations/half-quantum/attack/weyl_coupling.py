"""A quantum graviton that atoms emit at full strength but still masses don't feel.
Couple the quantum field only through the curvature: L = -(g/2) E_ij Qhat_ij on the atom's worldline.
Its effective stress tensor (Fourier, exp(-i w t + i k.x)) is T00 = -k_i k_j Q_ij/2, T0i = -w k_j Q_ij/2,
Tij = -w^2 Q_ij/2. Check: conserved; no mass or momentum (so no 1/r pull); same wave amplitude as a
moving mass distribution with quadrupole Q."""
import sympy as sp
w=sp.Symbol('w'); k=sp.Matrix(sp.symbols('k1:4'))
Q=sp.Matrix(3,3,lambda i,j: sp.Symbol('Q%d%d'%(min(i,j),max(i,j))))
T00=-(k.T*Q*k)[0]/2; T0=-w*Q*k/2; Tij=-w**2*Q/2
print("energy conserved:",sp.expand(w*T00-(k.T*T0)[0])==0,"; momentum conserved:",sp.expand(w*T0-Tij*k)==sp.zeros(3,1))
z={x:0 for x in k}
print("total mass and momentum at k=0:",T00.subs(z),list(T0.subs(z)))
# Real moving masses: total T^ij at k=0 must be (1/2) d^2/dt^2 sum m x_i x_j (tensor virial theorem).
t=sp.Symbol('t'); m1,m2=sp.symbols('m1 m2',positive=True); a=sp.Function('a')(t)   # two masses on a spring along x
x1,x2=a*m2/(m1+m2),-a*m1/(m1+m2); mu=m1*m2/(m1+m2)
F=mu*a.diff(t,2)                                   # tension force along the line
Txx=m1*x1.diff(t)**2+m2*x2.diff(t)**2+F*a           # kinetic part + stress in the spring
print("matches mass quadrupole:",sp.simplify(Txx-sp.Rational(1,2)*(m1*x1**2+m2*x2**2).diff(t,2))==0)
