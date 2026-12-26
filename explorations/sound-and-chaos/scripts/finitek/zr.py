import numpy as np
from prof import fun
from fk import BG
# claim-B throats near E-margin (l1 -> -inf): scalar range, Z range
for xi,l1,l2 in((1.,-6.,-.4),(1.,-15.,-.4),(1.,-40.,-.4)):
    F=fun(xi,um=3.,l1=l1,D=2.,l2=l2,wd=.12,tail=3e-4,lq=l1);b=BG(F,l1-7);b.setup();y=b.g[:-1];u,_,_,w,_,_=F(y);lK=np.log(np.exp(b.lc(y))*w)+b.logq(y)-y
    print(l1,'vB2 %.4f'%b.vB2,'logq %.1f'%b.logq(0.),'Dphi %.1f'%np.trapezoid(2*np.sqrt(u),y),'sqrt(2nd)*log(b2/b1)=%.1f'%(np.sqrt(12)*(l2-l1)),'log Z_h/Z_uv %.1f'%(lK[0]-lK[-1]),'min logZ/Zuv %.1f'%(lK[0]-lK.max()),'min u,w',u.min(),w.min())
