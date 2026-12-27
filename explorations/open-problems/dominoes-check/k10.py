# leading-order winding sum of 2501.02632 (eqs for xi^(n), G_Delta), t1=0, t2=pi/2-d. Smooth over the loop length u with a fixed smooth weight.
import numpy as np
from mpmath import mp,hyp2f1,gamma,mpf,mpc,sqrt,pi
mp.dps=20
D=mpf('0.8')
def G(xi):
    z=mpc(xi**2,1e-12); return complex(2**-D*gamma(D)/((2*D-1)*sqrt(pi)*gamma(D-.5))*xi**D*hyp2f1(D/2,D/2+.5,D+.5,z))
# tabulate G in log xi
lx=np.concatenate([np.linspace(-14,-.4,300),np.linspace(-.4,.4,801),np.linspace(.4,40,900)])
T=np.array([G(mp.e**mpf(x)) for x in lx])
print('G at large xi ->',T[-1],' (constant, does not decay)')
us=np.linspace(.6,3.4,561); w=np.exp(-.5*((us-2)/.4)**2); w/=w.sum()
for k in (1,2,4,8,12,16):
    d=10.**-k; tot=0
    for u,ww in zip(us,w):
        n=np.arange(1,int((np.log(2/d)+18)/u)+2)
        l=-(np.logaddexp(n*u,-n*u)-np.log(2))-np.log(d); l=np.clip(l,-14,40)
        g=np.interp(l,lx,T.real)+1j*np.interp(l,lx,T.imag); g[l<=-14]=0
        tot+=ww*2*g.sum()
    print('cos t2=1e-%d  smoothed winding sum = %.3f%+.3fi   |.|/ln(1/cos t)= %.3f'%(k,tot.real,tot.imag,abs(tot)/np.log(1/d)))
print('predicted slope 2<1/u>|G_inf| =',2*np.sum(w/us)*abs(T[-1]))
