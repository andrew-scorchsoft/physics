from onset import *;import sys
from scipy.optimize import brentq
kind=sys.argv[1];gr=Grid(int(sys.argv[2]),int(sys.argv[3]));wk=Weak(gr,80,24);np.seterr(all='ignore')
prof={'n12':lambda r:(1+r*r)**-6.,'n1.5':lambda r:(1+r*r)**-.75,'n2':lambda r:1/(1+r*r),'n4':lambda r:(1+r*r)**-2.,'n8':lambda r:(1+r*r)**-4.,'n3':lambda r:(1+r*r)**-1.5,
 'ring':lambda r:np.minimum(r,1e60)**2/(1+np.minimum(r,1e60)**2)**3,'flat':lambda r:1/(1+np.minimum(r,1e30)**8),'gauss':lambda r:np.exp(-np.minimum(r,1e10)**2)}[kind]
a,da=float(sys.argv[4]),float(sys.argv[5]);u=start(gr);h=[(0,0,u)]
u,ok=solve(gr,lambda r:a*prof(r),u);p=hess(gr,u)[0];h.append((a,p,u))
while abs(p-1)>1e-6 and len(h)<30:
    if p>.85 and len(h)>2:da=(1-p)*(h[-1][0]-h[-2][0])/(p-h[-2][1]);da=np.clip(da,-.03*a,.03*a)
    g=u+(u-h[-2][2])*da/(h[-1][0]-h[-2][0]);un,ok=solve(gr,lambda r:(a+da)*prof(r),g)
    if not ok:da/=2;print('halve',a,da);continue
    a+=da;u=un;p=hess(gr,u)[0];h.append((a,p,u))
P,h1,h2,G,z=hess(gr,u);D=[2,4,5,6,7,8,10]
s=np.log(h[-3][1]/P)/np.log(h[-3][0]/a)
print(kind,sys.argv[2:4],'a1=%.5f P=%.7f z*=%.4f h=%.4f,%.4f tr=%.4f g=%.3f dlnP/dlna=%.3f D:'%(a,P,z,h1,h2,h1+2*h2,G,s),' '.join('%g:%.5f'%(d,onset(gr,u,d,wk)/d) for d in D),flush=True)
