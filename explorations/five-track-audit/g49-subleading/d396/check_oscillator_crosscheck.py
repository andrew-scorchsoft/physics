import mpmath as m
import sympy as s
h,e,u=s.symbols('h e u')
K=lambda sign:(h-e)*s.gamma(1+h-e+sign*2*h)/(s.gamma(1+h-e)*s.gamma(1+sign*2*h))
for sign in (-1,1):
    exp=s.series((K(sign)/(h-e)).subs({h:u*h,e:u*e}),u,0,3).removeO().expand()
    assert s.simplify(exp-(1+sign*s.pi**2*h*(h-e)*u**2/3))==0
m.mp.dps=40
hh=m.mpf('0.17'); ee=m.mpf('0.035'); T=m.mpf('.7')
# Sum over oscillator occupations, independently of Gaussian formula.
g=1
for k in range(1,6):
    d2=2*hh/k
    g*=m.nsum(lambda n:m.exp(-d2)*d2**n/m.factorial(n)*m.exp(-k*T*n),[0,m.inf])
assert abs(g-m.exp(-2*hh*m.fsum((1-m.exp(-k*T))/k for k in range(1,6))))<m.mpf('1e-36')
f=lambda t:m.exp(-t*(hh-ee))*(1-m.exp(-t))**(-2*hh)
expected=m.beta(hh-ee,1-2*hh)
assert abs(m.quad(f,[0,1,10,m.inf])-expected)<m.mpf('1e-25')
vals=[]
for N in (8,32,128):
    q=lambda t:m.exp(-t*(hh-ee)+2*hh*m.fsum(m.exp(-k*t)/k for k in range(1,N+1)))
    vals.append(m.quad(q,[0,1/N,1,10,m.inf]))
assert vals[0]<vals[1]<vals[2]<expected
print('Poisson heat product converges to negative-power beta kernel:',*[m.nstr(v,8) for v in vals],m.nstr(expected,8))
print('Opposite cubic brackets, identical quadratic mass-shell test: PASS.')
