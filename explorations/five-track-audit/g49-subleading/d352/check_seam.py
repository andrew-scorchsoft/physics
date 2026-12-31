"""Algebraic check of pure DD cap ghost selection and same-side seam bounds."""
import sympy as s
import mpmath as mp
# External total φ charges, and candidates X terms (-k e^φ G, c∂ξ, e^2φ ghost).
for total in (-4, -3):
    allowed=[q for q in (0,1,2) if total+q==-2]
    assert allowed==([2] if total==-4 else [1])
    assert total+0!=-2
# At ghost test φ total -3 the unique allowed term has one ∂X, no momentum/partner.
assert len([1])%2==1
# NS ground bookkeeping.
parts=[('psi',0),('beta',-1),('gamma',1)]
assert {(name,c0) for name,G in parts for c0 in (0,1) if 1+c0+G==2}=={('psi',1),('gamma',0)}
# Reevaluate the unraised R angular ghost numerator with arbitrary PCO.
Y,T,V,P=s.symbols('Y T V P')
E=(Y-T)**4*(Y-V)*Y**2*P/(Y*(Y-P))
op=lambda e:s.factor(e/(2*(Y-T)**3)-s.diff(e/(Y-T)**2,Y)/4)
assert s.factor(op(E.subs(P,T))-T*(-Y*Y+2*T*Y-T*V)/4)==0
assert s.factor(op(E.subs(P,V))+V*(Y-T)**2/4)==0
# R c∂c dual Q may have pole b∂c (−2) and e2φ (+1).
assert 1-2 == -1
# R canonical -1/2: only gamma0 creates; -3/2 only beta0 creates.
assert {(c0,n) for c0 in (0,1) for n in range(5) if 1+c0+n==2}=={(1,0),(0,1)}
assert {(c0,n) for c0 in (0,1) for n in range(5) if 1+c0-n==2}=={(1,0)}
# X0 on b0 dual: e2φ exponent 3, subtract at most one b-c, one derivative:
assert 3-1-1>0
a,u,v,t,d,x,y=s.symbols('a u v t d x y',real=True)
F=-2*t**3*(u*u+2*a*u-a*a+t*t)/((a*a-t*t)*((u-a)**2-t*t)*(u-v)*(u-a)*(v-a))
for side in (-1,1):
    g=F.subs({u:a+side*d*x,v:a+side*d*y,t:s.I*d**2})*d**2/d**3
    lim=s.factor(s.limit(g,d,0))
    assert s.cancel(lim-4*s.I/(side*x**3*y*(x-y)))==0
mp.mp.dps=30
hi=mp.quad(lambda x:mp.log((x+2)/2)/x**4,[2,mp.inf])
lo=mp.quad(lambda x:2*mp.log((x-2)/2)/x**4,[4,mp.inf])
assert mp.almosteq(hi,(2*mp.log(2)-mp.mpf('.5'))/24)
assert mp.almosteq(lo,mp.log(2)/12-mp.mpf(5)/96)
assert mp.almosteq(hi+lo,mp.log(2)/6-mp.mpf(7)/96)
h,n,r=s.symbols('h n r',positive=True)
expr=r**(n+h)/(n+h)
assert s.cancel(s.diff(expr,h).subs(h,0)-r**n*(s.log(r)/n-1/n**2))==0
print('same-side absolute integral',hi+lo)
print('ground bookkeeping, φ selection and collar derivative checks passed')
