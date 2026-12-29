"""kappa: weight of the 1/p^2 (massless) pole in the transform of the average of K_m, eq. (k4).
Small p: int d^4x e^{-px} f(tau) -> (2 pi/p^2) int f d(tau^2). The link term gives exactly 1/p^2.
Term by term over the Poisson law, with c^2=24/(pi rho), a=m^2 c, r_n=Gamma(n+1/2)/n!:
  kappa = 1-(a/4) sum_n r_n h(a sqrt n), h(y)=J1(sqrt y)/sqrt y   (Abel sense)."""
import mpmath as mp
mp.mp.dps=30
# --- closed small-a form by Mellin transform: kappa = -a^2[(ln4+5/2-2g-ln a)/256 - D0/64]+...
r=lambda n:mp.gamma(n+mp.mpf(1)/2)/mp.gamma(n+1)
# D0: finite part of sum r_n n^{-z} at z=-1/2; r_n sqrt n=1-1/(8n)+1/(128n^2)+5/(1024n^3)-21/(32768n^4)-...
co=[1,-mp.mpf(1)/8,mp.mpf(1)/128,mp.mpf(5)/1024,-mp.mpf(21)/32768]
rest=mp.nsum(lambda n:r(n)*mp.sqrt(n)-sum(co[k]/n**k for k in range(5)),[1,mp.inf])
D0=mp.mpf(-1)/2+co[1]*mp.euler+co[2]*mp.zeta(2)+co[3]*mp.zeta(3)+co[4]*mp.zeta(4)+rest
a2=mp.mpf(24)/mp.pi                       # a^2 = a2 (ml)^4
C=a2*((mp.log(4)+mp.mpf(5)/2-2*mp.euler-mp.log(a2)/2)/256-D0/64)
print('analytic: kappa = -(ml)^4 [ %s + %s ln(1/(ml)^4) ]'%(mp.nstr(C,8),mp.nstr(a2/512,8)))
kap=lambda ml:-(ml**4)*(C+a2/512*mp.log(1/mp.mpf(ml)**4))
# --- direct sum, Abel regulated by exp(-(eps x)^2)-type cut-off taken to zero, x=sqrt(a) n^(1/4)
import numpy as np
from scipy.special import j1,gammaln
def direct(ml):
    a=float(mp.sqrt(a2))*ml**2; out=[]
    X=80.; n0=int((X/np.sqrt(a))**4)+1          # exact sum to n0 is too long for tiny ml: use dyadic blocks
    def cut(x,s): return np.exp(-(x/s)**2)
    for s in(9.,13.,18.):
        N=min(200000,n0); n=np.arange(0,N+1.); x=np.sqrt(a)*n**.25
        with np.errstate(all='ignore'): h=np.where(x>0,j1(x)/x,.5)
        t=np.exp(gammaln(n+.5)-gammaln(n+1))*h*cut(x,s); S=t.sum()-t[-1]/2
        # tail by integral in x: n=x^4/a^2, r_n=n^-1/2(1-1/8n+1/128n^2), plus -f'(N)/12 (negligible)
        xs=np.linspace(np.sqrt(a)*N**.25,8*s,400001); nn=xs**4/a**2
        g=nn**-.5*(1-1/(8*nn)+1/(128*nn**2))*j1(xs)/xs*cut(xs,s)*4*xs**3/a**2
        w=np.ones_like(xs);w[1:-1:2]=4;w[2:-1:2]=2; S+=(g*w).sum()*(xs[1]-xs[0])/3
        out.append(1-a/4*S)
    return out
def direct0(ml):                                 # remove the 1/s^2 error of the cut-off, from two pairs of cut-offs
    d=direct(ml); e=(d[2]*324-d[1]*169)/155; f=(d[2]*324-d[0]*81)/243; return e,f
if __name__=='__main__':
    print(' ml     direct sum, cut-off removed (two ways)   closed form   ratio    formula under test')
    for ml in(.1,.2,.3,.5,.7,1.,1.3):
        e,f=direct0(ml); print(f'{ml:4.1f}   {e:+.8f} {f:+.8f}          {float(kap(ml)):+.8f}   {e/float(kap(ml)):.4f}   {-(ml**4)*(.118+.0149*np.log(1/ml**4)):+.8f}')
