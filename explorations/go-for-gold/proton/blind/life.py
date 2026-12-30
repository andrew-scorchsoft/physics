import numpy as np
from scipy.integrate import quad
hb=6.582e-25;yr=3.156e7;mn=.93957;mp=.93827;mK=.4976;mKp=.49368;mpi=.13957
A=2.5;al=1/40.
y=.01658;Wn=.0443*.109/.0398+.109
G=lambda W,c,m,mm,M:(4*np.pi*al*A)**2/M**4*W**2*c**2*m/(32*np.pi)*(1-mm**2/m**2)**2
T=lambda g:hb/g/yr
M=1e16
print('n>K0 nu, MX=MXp=1e16, alpha=1/40, A=2.5: tau=%.2e yr'%T(G(Wn,2*y,mn,mK,M)))
print('  MX limit from 7.8e32: %.2e GeV'%(M*(7.8e32/T(G(Wn,2*y,mn,mK,M)))**.25), ' for 1e34:%.2e'%(M*(1e34/T(G(Wn,2*y,mn,mK,M)))**.25))
print('generic p>pi0 e (c=1,2): %.2e'%T(G(.1124,np.sqrt(5),mp,.135,M)))
print('  MX limit from 2.4e34: %.2e'%(M*(2.4e34/T(G(.1124,np.sqrt(5),mp,.135,M)))**.25))
# three-body p > K pi nu, contact estimate W3=W/f with f=.130 ; effective coeff W~.2*2y
def I3(m,m1,m2):  # int m E_nu dPhi3
    lam=lambda a,b,c:a*a+b*b+c*c-2*(a*b+b*c+a*c)
    f=lambda s:(1/(2*np.pi))*(1-s/m**2)/(8*np.pi)*np.sqrt(lam(s,m1**2,m2**2))/s/(8*np.pi)*m*(m*m-s)/(2*m)
    return quad(f,(m1+m2)**2,m**2)[0]
ph3=I3(mp,mK,mpi)/(2*mp)/.130**2; ph2=mp/(32*np.pi)*(1-mK**2/mp**2)**2
print('ratio Gamma(K pi nu)/Gamma(K nu) contact ~ %.1e'%(ph3/ph2))
g=G(Wn,2*y,mn,mK,M); tn=T(g)
print('p>K pi nu tau ~ %.0e yr when n>K0nu = %.1e ; at n limit 7.8e32 -> %.0e'%(tn/(ph3/ph2),tn,7.8e32/(ph3/ph2)))
kst=(1-.8917**2/mp**2)**2/(1-mK**2/mp**2)**2; print('K* two-body phase space rel to K: %.3f (x3 pol. ~%.2f)'%(kst,3*kst))
