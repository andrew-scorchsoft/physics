# scaling solution in the inner throat: N=n x^2, s=c x^.5, S~x^-k, h=b/S=h1 x
import numpy as np
from scipy.optimize import brentq
def sols(qt,r,m2=100.):
    g=10*qt; A=4*g*g*(1+3*r*r)/r**2
    def ev(k):
        # u n = A/(k-1)^2 ; n(3/2-k)/2 = m2-u  -> quadratic for u
        B=A/(k-1)**2; al=(1.5-k)/2
        # al*B/u = m2-u -> u^2 - m2 u + al B=0
        out=[]
        d=m2*m2-4*al*B
        if d<0: return out
        for sg in(1,-1):
            u=(m2+sg*np.sqrt(d))/2
            if u<=0: continue
            n=B/u; c2=4*k/r/(0.25+u/n)
            res=2*n-(2/r**2+12)+u*(k-1)*r*c2/2-(r/4)*c2*(n/4+m2+u)
            out.append((sg,res,u,n,c2))
        return out
    e=10.0**np.arange(-9,-1.9,.5); ks=np.unique(np.concatenate([np.linspace(1.001,12,3000),2-e,2+e,[2.]])); R=[]
    B=A/(ks-1)**2; al=(1.5-ks)/2; d=m2*m2-4*al*B
    for sg in(1,-1):
        with np.errstate(all='ignore'):
            u=(m2+sg*np.sqrt(np.where(d<0,np.nan,d)))/2; u=np.where(u>0,u,np.nan); n=B/u; c2=4*ks/r/(0.25+u/n)
            f=2*n-(2/r**2+12)+u*(ks-1)*r*c2/2-(r/4)*c2*(n/4+m2+u)
        for a in np.nonzero(f[:-1]*f[1:]<0)[0]:
            ff=lambda K:[e for e in ev(K) if e[0]==sg][0][1]
            K=brentq(ff,ks[a],ks[a+1],xtol=1e-15,rtol=1e-14); e=[e for e in ev(K) if e[0]==sg][0]; R.append((K,)+e[2:])
    return R
if __name__=='__main__':
    for qt,rs in((.6,(.3,.45,.5,.5249,.55,.6,.8)),(.58,(.35,.41668,.45)),(.584,(.43884,)),(.57,(.357,.5)),(.68,(1,1.18,1.4)),(.7,(1.65,3)),(.75,(2,))):
        for r in rs: print(qt,r,[tuple(round(float(a),4) for a in s) for s in sols(qt,r)])
