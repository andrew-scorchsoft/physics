# uniform (planar) limit against Hartnoll-Tavanfar 1008.2828 eq 3.2. B=(8/3) beta_hat, h=m_hat/sqrt2, 1/k^2=g_inf
import numpy as np
from scipy.optimize import fsolve
from scipy.integrate import quad
for B,h in((1000,.5),(100,.5),(30,.5),(100,.25),(100,.65)):
    def F(v):
        z,k,y=v;I=quad(lambda x:max(x*x-h*h,0)**1.5,h,y)[0];K=max(y*y-h*h,0)**.5;P=B*I;R=B*(K**3*y-I)
        return [z*z*k*k-(.75*P+.25*R+3-2*z*k*k+y*y*z*z*k*k), k*k-(.25*(P-R)+3-k*k-z*k*k-y*y*z*z*k*k), .25*B*K**3-2*z*k*k*y]
    best=None
    for g in [(2,.7,.55),(3.8,.47,.6),(9,.23,.67),(2,.7,.45),(6,.35,.67),(15,.2,.69)]:
        s,_,f,_=fsolve(F,g,full_output=1)
        if f==1 and s[0]>1.01 and s[2]>h: best=s
    if best is None: print(B,h,'none'); continue
    z,k,y=best; m2=2*h*h; bh=3*B/8
    print('B %g h %g z %.6f | h_inf^2: 2y^2=%.8f (z-1)/z=%.8f | g_inf^2: ours %.7f, eq 3.2 %.7f'%(B,h,z,2*y*y,(z-1)/z,1/k**4,36*(z-1)*z**4/(((1-m2)*z-1)**3*bh**2)))
