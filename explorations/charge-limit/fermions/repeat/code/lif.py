import numpy as np
from scipy.optimize import brentq
from bvp import eos
from lib import *
def lif_b(x,Z): # b for given Z
    A=np.sqrt((Z-1)/(2*Z));w=x*A;n,E,P=eos(np.array(w))
    # k2 = b x n/(4 Z A); sigma eq: k2(2+Z+Z^2 A^2)+b(E-P)/2=3
    q=x*n/(4*Z*A);b=3/(q*(2+Z+Z*Z*A*A)+(E-P)/2);k2=b*q
    chk=Z*k2*(2+Z)-(3+Z*Z*k2*A*A+.5*b*(E+3*P)); ham=k2*(1+2*Z)-(3-Z*Z*k2*A*A+b*P)
    return float(b),float(k2),float(chk),float(ham)
if __name__=='__main__':
    m=.36;x=2**.5/m;b,k2,c,h=lif_b(x,2.);print('z=2,mhat=.36: beta_hat=',b/m**4,'checks',c,h)
    for bh in [5,10,40]:
        m=.7;x=2**.5/m;Z=brentq(lambda Z:lif_b(x,Z)[0]/m**4-bh,1/(1-m*m)+1e-6,500);print('mhat .7 betahat',bh,'Z',Z)
    m=.55;x=2**.5/m
    for bh in [.01,1e6]:
        Z=brentq(lambda Z:lif_b(x,Z)[0]/m**4-bh,1/(1-m*m)+1e-9,1e6);print('mhat .55 betahat',bh,'Z',Z,'eq3.5',36/(1-m*m)**1.5*(1/bh-1/12-0) if 0 else 36/((1-m*m)**1.5*bh),'1/(1-m2)',1/(1-m*m),'eq3.3',1/(1-m*m)+6**(4/3)*m**(2/3)/((m*m-1)**(4/3 if 0 else 2)**(2/3)*(2*m**4-7*m*m+6)**(2/3)*bh**(2/3)))
    from trace import trace,folds
    for x,b in [(2.5,1.),(2.5,10.),(2.,30.)]:
        r=trace(x,b,amax=60);o,T=shoot(r[-1,0],r[-1,1]/x,x,b,1e-10,10.,True)
        i=np.argmin(abs(T[:,4]/T[:,5]-T[:,4]/T[:,6])*100+abs(T[:,1]-0)*0+1e3*(T[:,0]<1)+1e3*(T[:,5]>.95)) 
        Z=brentq(lambda Z:lif_b(x,Z)[0]-b,1/(1-2/x**2)+1e-6,500)
        print(x,b,'amax reached',r[-1,2],'folds',folds(r),'profile t/s min-mid', [round(float(v),3) for v in (T[:,4]/T[:,5])[::max(1,len(T)//14)]],'Z pred',Z)
