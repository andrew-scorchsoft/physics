import numpy as np
from numpy.polynomial.legendre import legval
# (A) free (generalised free) field on R x S^3 (d=4), scalar primary dimension D: ell-mode occupied equally in all m by k quanta (pure energy eigenstate)
# G0(theta)=1/(2-2cos)^D (unit norm). s=prim modes n=0,l: G0=sum_l A_l C_l^1(cos) e^{-i(D+l)t}+...
# lowest-n coefficient from expansion of (1-2 q cos + q^2)^-D : coefficient of q^l, top Gegenbauer component.
import sympy as S
def lead(D,l):   # projection of C_l^{(D)}(x) on C_l^{(1)}(x): ratio of leading coefficients
    lc=lambda a:S.Rational(2)**l*S.rf(S.nsimplify(a),l)/S.factorial(l)
    return float(lc(D)/lc(1))
for D in (2,3,4):
  for l in (1,2,3):
    th=np.linspace(.2,np.pi,2000); U=np.sin((l+1)*th)/np.where(np.sin(th)<1e-9,1,np.sin(th)); U[-1]=(-1)**l*(l+1)
    G0=(2-2*np.cos(th))**(-D); a=lead(D,l)
    # smallest k such that G0+2k a U/(2l+..)=0 somewhere; occupation k in each of (l+1)^2 modes -> dG=2k*a*U
    r=-G0/(2*a*U); k=r[U<0].min()
    print('D',D,'l',l,'occupation needed per mode',round(k,4),'at theta',round(th[U<0][r[U<0].argmin()],3),'E(k=1)=',(D+l)*(l+1)**2)
# (B) AdS3 boundary gravitons: circle-average of log 2pt length vs BTZ at equal energy, second order: F=phi+e cos(n phi)
bad=0
for r in np.linspace(.05,6,60):
  for n in range(1,12):
    for s in np.linspace(.05,np.pi,60):
      L=n**2/2-r**2*(1-np.cos(n*s))/(4*np.sinh(r*s/2)**2)
      R=(s/(2*r)/np.tanh(r*s/2)-1/r**2)*(r**2*n**2/2+n**4/2)
      bad+= L>R+1e-9
print('violations of averaged inequality',bad)
# (B') pointwise finite check: dL(phi,s) for F vs equal-energy BTZ
r=1.;n=2;e=.1;p=np.linspace(0,2*np.pi,4001)[:-1]
F=lambda p:p+e*np.cos(n*p);F1=lambda p:1-e*n*np.sin(n*p);F2=lambda p:-e*n*n*np.cos(n*p)
E=np.mean(r*r*F1(p)**2+(F2(p)/F1(p))**2); rb=np.sqrt(E)
for s in (.3,1,np.pi):
  L=2*np.log(np.sinh(r*(F(p+s)-F(p))/2))-2*np.log(r)-np.log(F1(p)*F1(p+s)); Lb=2*np.log(np.sinh(rb*s/2)/rb)
  print('s',round(s,2),'BTZ',round(Lb,5),'excited: min,mean,max',L.min().round(5),L.mean().round(5),L.max().round(5))
