# weak neutral source on planar AdS-Schwarzschild. phi(b)=horizon-regular solution, u=(b phi')^2/(2n), source dim a/2=d-Delta (std quant.)
# 1-2n vB^2/d = I2:=int x^n u ;  1-n cs^2 = a*I1 , I1:=int (u/x)(1-x^d).  Test vB^2-(1+cs^2)/2 = (1/2n)[a I1 - d I2]
import mpmath as mp
mp.mp.dps=30
for n in (2,3,4):
  d=n+1
  for s in [0.02,0.1,0.25,0.5,0.75,1.0,1.25,1.45]:   # s=d-Delta source exponent
    if s>=d/2: continue
    if s==0.5 and False: continue
    s=mp.mpf(s)
    # phi in y=x^d regular at y=1: phi= y^{s/d} 2F1(s/d,s/d;1;1-y)... check: exponents s/d,1-s/d at 0
    A=s/d
    ph=lambda x: x**s*mp.hyp2f1(A,A,1,1-x**d)
    dp=lambda x: s*x**(s-1)*mp.hyp2f1(A,A,1,1-x**d)-x**s*d*x**(d-1)*A*A*mp.hyp2f1(A+1,A+1,2,1-x**d)
    if s==mp.mpf(0.5):
      x=mp.mpf('.6'); m2=s*(s-d)
      print('  ode residual',mp.nstr(mp.diff(lambda t:t**(-n)*(1-t**d)*dp(t),x)-m2*ph(x)*x**(-n-2),3))
    x0=mp.mpf('1e-6'); ux0=(x0*dp(x0))**2/(2*n)
    u=lambda x:(x*dp(x))**2/(2*n) if x>x0 else ux0*(x/x0)**(2*s)
    I2=mp.quad(lambda x:x**n*u(x),[0,.1,.5,1]); 
    I1=mp.quad(lambda t:(u(mp.e**(-t))*(1-mp.e**(-d*t))),[0,1,5,13.8155,60/(2*float(s))+13.8155])
    print(n,'s=d-Delta=%.2f'%s,'1-n cs2 %.5g'%(2*s*I1),'1-2n vB2/d %.5g'%I2,' ratio a I1/(d I2)=%.6f'%(2*s*I1/(d*I2)))
