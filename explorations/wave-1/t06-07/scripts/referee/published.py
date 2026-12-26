"""Check the referee engine against numbers printed in arXiv 2612.01349 (supplement, 'Keeping the exponents and
changing the logarithms') and 2403.00051 (appendix at Z=1). L = R - X + a X^2 + d Riem.F.F, X = F^2, electric hole, even tide."""
import numpy as np
from lin import *
from shifts import frame, shift
from logs import logs
want=['S2','SSb','FWF','S3','S2Sb']; bg=corrected_background(0.,want)
dx=lambda z,g:2*(g+1)*z[6]+z[0]-z[1]
def even_mode(l,g):
    NR,NL,B=frame(l,0.,g); ph=NR@np.linalg.svd(B)[2][:2].T; return ph@np.linalg.svd(ph[[5,7],:])[2][-1]
for l,(ca,cd,pre) in {2:(20,31,-24/35),3:(44,67,-10/21)}.items():
    ob,_=logs(l,0.,want[:3],bg); NR,NL,B=frame(l,0.,l-1); NR3,NL3,B3=frame(l,0.,l+1)
    R=NR@np.linalg.svd(B)[2][:2].T; U,s,V=np.linalg.svd(B3); e=even_mode(l,l-1); c=np.linalg.lstsq(R,e,rcond=None)[0]
    k={op:dx((NR3@V[:2].T@((U[:,:2].T@U[:,:2])@(ob[op]@c)/s[:2])).real,l+1)/dx(e,l-1) for op in ob}
    X2=2*k['S2']+2*k['SSb']; WFF=2*k['FWF']; tot_a=X2; tot_d=X2+WFF   # Riem.F.F = Weyl.F.F + X^2 on shell (up to R F^2 terms)
    print('l=%d kappa: ours a %.8f d %.8f | published %.8f %.8f'%(l,tot_a,tot_d,pre*ca,pre*cd))
for l in (2,3):
    for g,sg,pub in ((l-1,-1,4*(l-1)*l*(l+1)/(4*l*l-1)),(l+1,1,4*l*(l+1)*(l+2)/((2*l+1)*(2*l+3)))):
        r=shift(l,0.,g,want,bg); m=2*(r['S3'][0]+3*r['S2Sb'][0]).real; m2=(2*r['S2'][0]+2*r['SSb'][0]).real
        print('l=%d exponent %d: X^3 shifts (even is the published one, %.6f):'%(l,g,4*pub),np.linalg.eigvals(m).round(6),'| X^2 shifts (odd, even):',np.linalg.eigvals(m2).round(6))
