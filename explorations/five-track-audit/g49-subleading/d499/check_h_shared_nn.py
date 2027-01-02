import sympy as s
P,a,w,h=s.symbols('P a w h',positive=True)
zeta=s.sqrt((P-1)/P)
# Signed holomorphic branch zeta->1 at infinity: D denominator P*zeta.
image=s.cancel((s.diff(zeta,P)*(1/(zeta-1)-1/(zeta+1))).simplify())
assert s.simplify(image+1/(P*zeta))==0
H=(zeta+1/zeta)/2
B=(zeta-1/zeta)/2
assert s.simplify(H-(2*P-1)/(2*P*zeta))==0
assert s.simplify(B+1/(2*P*zeta))==0
# Three bottom phi−1 operators with e^φ G: bc products cancel the three inverse
# pair powers of phi. At V=infinity remaining P factor is P(P−1) in common sign.
assert s.simplify(P*(P-1)*image*H+(2*P-1)/2)==0
assert s.simplify(P*(P-1)*image*B-s.Rational(1,2))==0
orbit=[s.Rational(1,2),s.Integer(2),s.Integer(-1)]
assert sum(2*p-1 for p in orbit)==0
assert sum(1/(p*(p-1)) for p in orbit)/3==-1
# Evaluate PCO site polynomials through signed complex branches; P=1/2 at DD,
# P=-1,2 on NN; no absolute square root of P(P−1).
for p in orbit:
 z=s.sqrt((p-1)/p);g=-1/(p*z)
 assert s.simplify(p*(p-1)*g*(z+1/z)/2+(2*p-1)/2)==0
 assert s.simplify(p*(p-1)*g*(z-1/z)/2-s.Rational(1,2))==0
print('signed sheet and three PCO site longitudinal mean PASS')
# local coordinate of V(infinity) in B.1 cubic
f3=(w-2*a)/(2*w)
Z=s.sqrt(s.cancel((f3-1)/f3))
assert s.limit(Z,w,0)==1 and s.limit(s.diff(Z,w),w,0)==1/(2*a)
# distance to DD image =2*Z0, normal order Gaussian radius 1/(4 alpha)
assert s.simplify(s.limit(s.diff(Z,w)/(2*Z),w,0)-1/(4*a))==0
# central C0,V1,Y∞ e^φ G contraction, strip P-independent p coefficient.
# bc*phi*eta produces (P−1) at infinity, Gψ gives (1/(P−1))*(1/P−1/(P−1)).
assert s.cancel((P-1)*(1/(P-1))*(1/P-1/(P-1))+1/(P*(P-1)))==0
# antisymmetric spin contraction exactly vanishes for arbitrary real momentum,
# independent of unknown common tensor normalization.
v=s.Matrix(s.symbols('p0:4'));M=s.Matrix(4,4,s.symbols('m0:16'));A=M-M.T
assert s.expand((v.T*A*v)[0])==0
# d=4 Gaussian first two moments. Long strip tails of shared momentum p²:
t,ell,T=s.symbols('t ell T',positive=True)
# integral_{R4}p² exp(-t p²)= 2π²/t³.
r=s.symbols('r',positive=True)
assert s.simplify(s.integrate(2*s.pi**2*r**5*s.exp(-t*r*r),(r,0,s.oo))-2*s.pi**2/t**3)==0
u=s.symbols('u',positive=True)
assert s.simplify(s.integrate(s.integrate((t+u+ell)**-3,(u,T,s.oo)),(t,T,s.oo))-1/(2*(2*T+ell)))==0
print('B.1 image Gaussian, central tensor, antisymmetric contraction and joint p² tail PASS')
