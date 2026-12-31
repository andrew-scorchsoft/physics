"""Symbolic check of D312 conditional hypermetric coefficient identities."""
import sympy as S
b,s,k,c,t,r=S.symbols("b s k c t r")
# g_s=t, bare W coordinate mapped radially to r_R
rR=r*(1+s*t*r)
V=(1+b*t*rR)/rR
normK2=1/V
Jrad=(1+s*t*r)**2*(1+2*s*t*r)
series=lambda f:S.simplify(S.diff(f,t).subs(t,0))
j=s
d=series((rR/r)**2)/r
e=series(normK2/r)/r
h=series(S.sqrt(normK2/r))/r
q=series(V*r*Jrad)/r
assert S.simplify(d-2*s)==0
assert S.simplify(e-(s-b))==0
assert S.simplify(h-(s-b)/2)==0
assert S.simplify(q-b-3*s)==0
assert S.simplify(4*j+8*h-3*e+q-4*d)==0
assert S.simplify(8*(h+k)-3*(e+2*c)+q-8*k+6*c-(8*h-3*e+q))==0
print("Taub-NUT radial map: d,e,h,q=",d,e,h,q)
print("Metric/source/mass/mixing/measure relation and frame redefinitions pass")
