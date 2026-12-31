"""<a a w wbar>: quadrature of the correlator vs closed form vs field theory; units g5^2=a'=1."""
from mpmath import *
mp.dps=20
def amp(s,t,sg):   # sg=+1: S^+ at position 3 with Psi1(1) Psibar1(2)
    # integrand x^{-s-2}(1-x)^{-t}[ (rho+1/rho)/2 (1+s) + sg*s*(rho-1/rho)/2 ]; continue x^{-s-2} by one IBP-free split
    rho=lambda x:(1-x)**-.5
    h=lambda x:(1-x)**(-t)*((rho(x)+1/rho(x))/2*(1+s)+sg*s*(rho(x)-1/rho(x))/2)
    h0=1+s; h1=h0*t+sg*s/2                               # h(0), h'(0)
    a=quad(lambda x:x**(-s-2)*(h(x)-h0-h1*x),[1e-9,1e-4,.01,.3,.9,.999,1])
    return a+h0/(-s-1)+h1/(-s)                    # tachyon pole term h0/(-1-s) must cancel analytically
for s,t in ((-.3,-.2),(-.05,-.08),(-.01,-.007),(-.001,-.0007)):
    s,t=mpf(s),mpf(t);u=-s-t
    B=beta(-s,.5-t)
    for sg in (1,-1):
        cl=-u*B if sg==1 else t*B
        M=amp(s,t,sg); ex=(u-t)/(2*s)
        print(nstr(s,4),nstr(t,4),sg,"quad",nstr(M,10),"closed",nstr(cl,10),"contact=M-exch",nstr(M-ex,8))
