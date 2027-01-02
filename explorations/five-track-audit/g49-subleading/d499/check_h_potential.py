import sympy as s
x,z,a=s.symbols('x z a',positive=True)
# D488 full lower potential P3, with combined tail J3 and central J3.
Jc=(9*x**6-27*x**5+9*x**4+27*x**3+3*x*x-21*x-22)/(72*x*x*(x-2)*(x-1)**2*(x+1))
E4c=(-9*x**6+27*x**5-9*x**4-27*x**3-3*x*x+21*x+22)/(288*x**6-864*x**5+288*x**4+864*x**3-576*x*x)
assert s.cancel(E4c+Jc/4)==0
Jt=(1121931*z**10+236196*z**9-204849*z**8+224532*z**7+953946*z**6+183996*z**5+26298*z**4-11844*z**3-2933*z*z-48*z+7)/(4*(z-1)*(z+1)**3*(3*z-1)*(3*z+1)*(9*z-1)**2*(9*z+1)**2)
E4L=-(19*x**10+144*x**9-7088*x**8-9216*x**7+24231424*x**6+221257728*x**5+1548066816*x**4-16625958912*x**3-156370010112*x*x-75676778496*x+557256278016)/(1152*(x-36)*(x-12)*(x-4)**2*(x+4)**2*(x+12)*(x+36)**3)
E4R=(19*x**10+144*x**9-1904*x**8+364032*x**7+30037504*x**6+155566080*x**5+390832128*x**4-14810480640*x**3-123882504192*x*x-89436192768*x+309586821120)/(1152*(x-36)*(x-12)*(x-4)**2*(x+4)**2*(x+12)*(x+36)**3)
radius=(36+x)/(36-x)
assert s.cancel(E4L+Jt.subs(z,x/36)/(8*36)+s.diff(radius,x)/(32*radius))==0
assert s.cancel(E4R-Jt.subs(z,x/36)/(8*36)+s.diff(radius,x)/(32*radius))==0
assert s.cancel(E4L-E4R+Jt.subs(z,x/36)/(4*36))==0
# B aligned exact E1 left and compact. Same cancellation as D490 i1, but
# no second DD edge inside this CP word, so retained T remains.
ratio=16*a*a*x/(4*a*a-x)**2
B1L=(x+36)/(32*x*(x-36));B1C=-1/(32*x);B1R=0
assert s.factor(B1L+s.diff(ratio.subs(a,3),x)/(32*ratio.subs(a,3)))==0
y0=16*a*a/(4*a*a+1)**2
assert s.cancel(ratio.subs(x,1)-y0/(1-y0))==0
# Actual cutoff q_c : B total E1=log ratio(q_c)/32 =−T/32−log(α)/16+o(1).
assert s.limit(ratio/x,x,0)==1/a**2
print('h wordA exact −P3; wordB aligned exact radius log and finite part PASS')

# Orthogonal wordB exact left−right difference is twice aligned, not each separately.
aL=16*3*x/((36-x)*(36+x));aR=(36-x)/(3*(36+x))
B1oL=(x*x+1296)/(16*x*(x*x-1296));B1oR=-9/(2*x*x-2592)
assert s.cancel(B1oL+s.diff(aL,x)/(16*aL))==0
assert s.cancel(B1oR+s.diff(aR,x)/(16*aR))==0
assert s.cancel(B1oL-B1oR-2*(B1L-B1R))==0
print('wordB orthogonal twice aligned after matched oriented tails, whole T and finite cancel in reduced invariant')
