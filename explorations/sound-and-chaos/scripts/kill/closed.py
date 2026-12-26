# closed-form counterexamples (R=neutral formula (n+1)/2n at mu rho=0)
from math import *
print('GB n=3, lam, vB2 vs 2/3, vs new floor (n-1)/2n+1/n=2/3')
for l in (.09,.01,-.01,-7/36): print(' %.4f %.5f'%(l,(2/3)*(1+sqrt(1-4*l))/2))
print('axion n=2: k/rh -> H=(eps+Txx)/Ts, vB2=(3-a/2)/4, check 3/(2(3-H)), k/T')
for a in (0,.1,1,2,4,5.9): 
    H=(6-3*a)/(6-a); T=(3-a/2)/(4*pi); print('  a=%.1f k/T=%.2f vB2=%.4f %.4f H=%.3f cs2(frozen lattice)=1/2'%(a,sqrt(a)/T,(3-a/2)/4,3/(2*(3-H)),H))
print('magnetic n=2, mu rho=0: 4piT=3-B2/4, vB2, orig formula=.75, new: 5/4-(1-1/2)H with H=(eps+Pperp)/Ts')
for B2 in (.1,1,4,8,11.9):
    Ch=3-B2/4; H=(3+3*B2/4)/Ch; print('  B/T^2=%.1f vB2=%.4f  new bound %.4f'%(sqrt(B2)/(Ch/4/pi)**2,Ch/4,1.25-H/2))
print('Dp neutral: n, theta, vB2,(n+1)/2n,cs2,(1+cs2)/2,(n-1)/2n+cs2')
for n in (2,4,5):
    if n==5: print('  D5 theta->-inf: vB2=1/2 vs .6'); continue
    th=-(n-3)**2/(5-n); print('  D%d %.3f %.4f %.4f %.4f %.4f %.4f'%(n,th,(n+1-th)/(2*(n-th)),(n+1)/(2*n),1/(n-th),(1+1/(n-th))/2,(n-1)/(2*n)+1/(n-th)))
