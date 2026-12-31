"""Independent cutoff-transport and dyadic termwise counterexample."""
import sympy as s
Q,c,R,a,h,r=s.symbols('Q c R a h r',positive=True)
k=s.symbols('k',integer=True,nonnegative=True)
Qp=Q+c*Q**2
fixed=s.series((1+c*Q)*s.exp(-R*Q)/Qp,c,0,2)
assert s.simplify(fixed.removeO()-s.exp(-R*Q)/Q)==0
moving=s.series((1+c*Q)*s.exp(-R*Qp)/Qp,c,0,2)
assert s.simplify(moving.removeO()-s.exp(-R*Q)/Q+c*R*Q*s.exp(-R*Q))==0
short=s.series((1+c*Q)*(1-s.exp(-R*Qp))/Qp,c,0,2)
assert s.simplify(short.removeO()+moving.removeO()-1/Q)==0
I_deriv=-a*(a+2)/(2*(1+a)**2)
assert s.diff(I_deriv,a).subs(a,1)==-s.Rational(1,8)
# 4D Gaussian normalized integral, local hard-factor expansion.
# ∫d^4ℓ (ℓ²)^k e^-rℓ² gives π² Γ(k+2)/r^(k+2).
term=s.simplify(h**k/s.factorial(k)*s.gamma(k+2)/r**k)
assert s.simplify(term-(k+1)*(h/r)**k)==0
assert term.subs(h,r)==k+1
for n in range(6):
    assert term.subs({k:n,h:r})==n+1
# Complete unexpanded Gaussian ratio (1+h/r)^-2 finite at equal scale.
assert ((r/(r+h))**2).subs(h,r)==s.Rational(1,4)
print('Independent fixed/moving stub transport, finite derivative and comparable-shell counterexample pass.')
