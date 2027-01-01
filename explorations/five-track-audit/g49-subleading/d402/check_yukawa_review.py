"""Independent rational audit of Yukawa collar, tangent and lower residues."""
import sympy as s
from itertools import combinations
R=s.Rational
u,v,q,p,r,x,d,t,e,b=s.symbols("u v q p r x d t eps beta")
simp=lambda z:s.factor(s.cancel(s.together(z)))
eq=lambda a,b: None if simp(a-b)==0 else (_ for _ in ()).throw(AssertionError(simp(a-b)))
# Wick sum b(q) and c(0)c(1)c(z)c(infty), from SWY three-c sign.
z=s.symbols("z")
G=lambda z:(1-z)/q+z/(q-1)-1/(q-z)
eq(G(z), z*(1-z)/(q*(q-1)*(q-z)))
# Bosonise the real normal fermion against charges +1/2,-1/2.
# For u,v>1 choose obvious square-root branches, then rational continue.
M=(s.sqrt(u-1)/s.sqrt(v-1)+s.sqrt(v-1)/s.sqrt(u-1))/(2*(u-v))
Phi=q*q*(q-1)*(q-u)**2*(q-v)**2/(u*v*(u-v)*s.sqrt(u-1)*s.sqrt(v-1))
B=[simp(G(v)*Phi*M),-simp(G(u)*Phi*M)]
# A.28 has -1/4 (2 derivative_eta + derivative_rest), strip relative
# conversion 2 uses BI-LAMBDA orientation and is not independently absolute.
I=1/(p-q)-1/(r-q)
def D(B):return simp(2*(2*(1/(p-q)**2-1/(r-q)**2)*B+I*s.diff(B,q)))
A1,A2=[D(Bl) for Bl in B]
AA=[simp(A.subs({v:u+d,p:u+t*d,r:u},simultaneous=True)) for A in [A1,A2]]
# Independent fixed-ratio nested charts; use the one-form in both dimensions.
# For mu orient the radial direction by increasing log u.
charts={
 "lambda":({u:1+x,d:e*x,q:1+b*x},x),
 "w":({u:x,d:e*x,q:b*x},x),
 "mu":({u:1/x,d:e/x,q:b/x},1/x)}
# lower rational kernels derived independently by multiplying the actual
# e^phi spin factors due to q at b, the b-c contraction, and the DD pair.
z0=1+e; g=(z0*(1-z0))/(b*(b-1)*(b-z0))
Bwn=g*b*b*(b-1)**2*(b-z0)**2/(z0*(1-z0)**2)
spin=(1+z0)/(2*(1-z0)*s.sqrt(z0))
Bln=g*b*(b-1)**2*(b-z0)**2/(s.sqrt(z0)*(1-z0))*spin
Bmn=g*b**3*(b-1)**2*(b-z0)**2/(z0**R(3,2)*(1-z0))*spin
low={k:simp(2*(2*((1+e*t-b)**-2-(1-b)**-2)*B
                  +((1+e*t-b)**-1-(1-b)**-1)*s.diff(B,b)))
     for k,B in [('lambda',Bln),('w',Bwn),('mu',Bmn)]}
# Legal cyclic even average, one real concrete orbit not chosen for cancellation.
ts=[R(2,5),R(5,3),-R(3,2)]; tref=[R(1,2),s.Integer(2),-s.Integer(1)]
assert sum(ts)/3==R(17,90)
mean_even=lambda poly:simp(sum(poly.subs(t,vv) for vv in ts+[1-vv for vv in ts])/6
                           -sum(poly.subs(t,vv) for vv in tref)/3)
assert mean_even(t)==0
M2=mean_even(t*t)
assert M2==3*(R(73,90)-R(1,2))**2
# general extra dε tangent exists even though two-ξ zero-form vanishes
for key,(sub,scale) in charts.items():
 F=simp((scale*(AA[0]+(1+e)*AA[1])).subs(sub,simultaneous=True))
 Tang=simp((scale*AA[1]).subs(sub,simultaneous=True))
 eq(s.limit(F,x,0),low[key])
 # Singular tangential part is universal 2t/epsilon, killed by even average.
 pole=simp(s.limit(e*Tang,e,0))
 eq(pole,2*t)
 tangent_finite=simp(s.limit(Tang-2*t/e,e,0))
 coeff=simp(s.diff(tangent_finite,t,2)/2)
 print(key,'even tangent dε coefficient times mean(t²):',coeff,'limit at x=0:',s.limit(coeff,x,0))
 assert coeff!=0
 # At x=0 finite tangent coefficient for the chosen orbit is nonzero.
 assert simp(M2*s.limit(coeff,x,0).subs(b,R(9,5)))!=0
 # Denominator inspection: strip rationalized F and eps*Tang show no x=0
 # or eps=0 factors in reduced denominators for generic b,t.
 for expr in [F,simp(e*Tang)]:
     den=s.denom(expr)
     assert den.subs({x:0,e:0})!=0
     print('  reduced denominator:',s.factor(den))
 # analytic cancellation ensures finite-ε lower subtraction for radial part
 # and joint regularity of dε even part on compact charts away from extra poles.
 print('  finite tangent normalized at b=9/5,x=0:',M2*s.limit(coeff,x,0).subs(b,R(9,5)))
compact=simp((AA[0]+(1+d/u)*AA[1]).subs({u:2,d:R(1,5),q:3}))
compact_even=mean_even(compact)
eq(compact_even,-R(224914015256,69062004297))
print('compact interior raw even form:',compact_even,'(not a physical integrated remainder)')
print('all independent Yukawa review checks passed')
