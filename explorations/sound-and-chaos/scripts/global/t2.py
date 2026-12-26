# GR and RN: dilation inequality, bald bound, RN curve
import numpy as np
n,d=2,3
def GR(a,N=4000):
    p=np.linspace(1e-4,1,N)*a/(1+a); b=p/(a*(1-p)**.25); bh=b[-1]
    q=(4-3*p)/(4*(1-p)**.75); x=((1+a)*p/a)**3; Ch=3*np.sqrt(1+a)/bh**2; C=Ch*(1+a)*(1-p); C0=Ch*(1+a)
    K=np.exp(np.log(1-p)/2) # e^{-phi/sqrt3}, phi=-(sqrt3/2)log(1-p)
    return b/bh,q,1-x,C*bh**3,C0*bh**3,3*a*(1+a)**3*bh**4
for a in (() if __name__!="__main__" else (.1,1,3,10,100)):
    y,q,f,C,C0,Q2=GR(a)
    lhs=q*f-(C0/d*(1-y**d)-(y**(1-n)-y**d)*(C0-C)/(2*n))
    R=C*y**d/q; Y=R*((n-1)*C0/C+d)-2*n*d*(1-f)
    print('GR a',a,'min dilation slack/(1-y)^2 %.4g'%np.min((lhs/(1-y+1e-300)**2)[:-5]),'E_bald/E %.5f'%((d+d*Q2/(2*n*(n-1)))/C0),'max|Y| %.1e'%np.max(abs(Y)),'vB2',R[-1]/4,3/(3+C0/C[-1]))
