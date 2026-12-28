"""Smaller checks: hand identities of Steps 2, 4, 5 with a general f; the edge Hessian; the box on page 1; Theorem 2 and 4 bounds;
and the D>4 formula by the same slide."""
import sympy as sp, numpy as np
R,u,x,Lam,l,mu,lam,V,U=sp.symbols('R u x Lambda l mu lambda V U',positive=True)
ok=lambda e: sp.simplify(e)==0
f=1-Lam*R**2/3
print('A. box, tiny diamond in static E: with rho=-4u^2 Y, phi=-2u^3 Y, Y=E_nn')
rho=-4*u**2; phi=-2*u**3
print('  (u phi)=u^2 rho-prime:', ok(sp.diff(u*phi,u)-u**2*sp.diff(rho,u)))
Xp=-(R*rho-phi).subs(u,R)/2/4                         # mu=4
Ut=R**3/3                                             # affine length of the ray from p to t=0: r=R+R^3Y/6, u=r+r^3Y/6
d=Ut-Xp; print('  stationary edge at',Xp,'Y; tips edge at',Ut,'Y; gap',d)
K4G=sp.pi*sp.integrate((u-u**2/R)*sp.diff(phi,u)**2,(u,0,R))*sp.Rational(2,15)/12      # <Y^2>=2E^2/15, lam mu/2=12
hess=4*sp.pi*4*d**2*sp.Rational(2,15)                 # E_2 = mu X^2 per solid angle (f=1)
print('  stationary:',sp.simplify(-K4G),' E^2;  tips:',sp.simplify(-K4G+hess),'E^2')
print('B. Theorem 2/4 numbers')
y=np.linspace(0,1,401); L=np.arange(2,20001)
s=y[None,:]+np.log(2*L)[:,None]; VV=1/(1+np.cosh(s)); print('  max of A-potential+V+1:',(L*(L+1))[:,None].__mul__(1/np.sinh(s)**2).__add__(VV+1).max(),' min l V:',(L[:,None]*VV).min(),' min lam/sinh^2:',((L*(L+1))[:,None]/np.sinh(s)**2).min(),'vs',np.exp(-2))
de=np.linspace(1e-4,.9999,20000); ra=1-de; aff=np.sqrt(2*np.sqrt(ra)/(1+ra)); print('  overlap <= exp(-d^2/16):',bool((aff<=np.exp(-de**2/16)+1e-15).all()))
print('C. D=n+2 tensor-harmonic waves')
n,k2,sd=sp.symbols('n k2 sd',positive=True)
# a=u^n(1-n B), (uB)''=u s'^2/(4n);   <a Rcal>_2 = u^(n-2)[ -1/4(k2+(n-1)(n-2)) s^2 + n(n-1)(n-2)/2 * t ],  t=(2/n)(s^2/4-nB)
S,B=sp.symbols('s B')
tr=2/n*(S**2/4-n*B)
curv=sp.expand(-(k2+(n-1)*(n-2))*S**2/4+n*(n-1)*(n-2)/2*tr)
print('  curvature term:',sp.factor(curv),'; referee-4 has -(n(n-1)(n-2)B + k2 s^2/4):',ok(curv+n*(n-1)*(n-2)*B+k2*S**2/4))
# test with s=u^m, phi=u^(n/2+m), n and m numeric. dE along k-push: A: a th_k ; V: -int a.  F=R^2 E, c=n(n+1)/(2R^2), dR=-1/2
def test(nn,m,kk):
    s_=u**m; ph=u**(sp.Rational(nn,2)+m)
    c=sp.Rational(m*m,4*nn); Bf=c*u**(2*m)/((2*m)*(2*m+1))     # (uB)''=c u^(2m-1)
    a2=-nn*Bf*u**nn
    cR=u**(nn-2)*(-(nn*(nn-1)*(nn-2))*Bf-kk*s_**2/4)
    athk=-sp.Rational(1,2)*sp.integrate(cR,(u,0,R)) 
    # d(a th_k)/du = -1/2 a Rcal exact with a=area element (check below)
    dF=-R*a2.subs(u,R)+R**2*athk+sp.Rational(nn*(nn+1),2)*sp.integrate(a2,(u,0,R))
    lamT=kk+sp.Rational(nn*(nn-2),4)
    # K=(2pi/32piG)Om int (u-u^2/R)ph'^2 -> 4GK=(1/4)... ; same slide as (two), times Om/(4 pi)
    dK=sp.Rational(1,8)*(sp.integrate((R**2-u**2)*sp.diff(ph,u)**2,(u,0,R))+R**2*sp.integrate(lamT*ph**2/u**2,(u,0,R)))
    left=sp.simplify(dF-dK); claim=-sp.Rational(nn*(nn+2),32)*sp.integrate(ph**2,(u,0,R))
    return sp.simplify(left-claim)
for nn in (3,4,5): print('  n=%d:'%nn,[test(nn,m,m*(m+nn-1)) for m in (2,3)],[test(nn,4,2*(2+nn-1))])
# exact background for the trace part: a th_k with a=r^n: th_k=-n/(2r); d/du(-n u^(n-1)/2)=-n(n-1)u^(n-2)/2 ok
