"""Independent gamma-kernel and physical forward B invariants."""
import sympy as s
A,B,N,t,alpha,wR,p9,q=s.symbols('A B N t alpha wR p9 q', positive=True)
# y=(1−t)/(1+t) maps dy, disk FP and real distance factors.
y=(1-t)/(1+t)
# express individual positive-base powers to avoid branch artifacts:
f=(1-A)*(2*t/(1+t))**(2*A-4)*(2/(1+t))**(-2*A-2*B)*(4*(1-t)/(1+t))**B*(4*t/(1+t)**2)*2/(1+t)**2
target=(1-A)/2*t**(2*A-3)*(1-t**2)**B
x,z=s.symbols("x z", positive=True)
f1=(2*t/x)**(2*A-4)*(2/x)**(-2*A-2*B)*(4*z/x)**B*(4*t/x**2)*2/x**2
assert s.simplify(s.powsimp(s.expand_power_base(f1,force=True),force=True)-t**(2*A-3)*(x*z)**B/2)==0
print('disk measure*integrand maps to (1−A)/2 t^(2A−3)(1−t²)^B exactly')
# beta relation is elementary via gamma recurrence.
assert s.simplify((1-A)*s.gamma(A-1)+s.gamma(A))==0
# Mostly-plus, left on shell and n w=N. W=wR/α', K=p9.
K,W,Q=s.symbols('K W Q', real=True)
kp2=-Q**2-(K+W)**2
# at F=0, a·b (reflection): kpar²−q²−(K²−W²)
B0=s.expand(alpha/2*(kp2-Q**2-K**2+W**2))
assert s.expand(B0-(alpha*kp2+alpha*K*W+alpha*W**2))==0
assert s.expand(B0-(-alpha*Q**2-alpha*K**2-alpha*K*W))==0
print('B(0)=−α′ q_perp²−α′ K²−N, with N=α′KW')
# N=0 independent four-open K polarization pair at α'=2; Garousi eq11:
Knum=-16*(B/4)*((-A-B)/4)
assert s.expand(Knum-B*(A+B))==0
print('massless spectator polarized beta numerator B(A+B) (up to overall sign convention)')
