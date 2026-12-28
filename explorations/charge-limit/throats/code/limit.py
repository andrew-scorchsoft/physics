# do asymptotically-AdS4 boson stars (scalar tuned to decay in AdS4) approach the marginal throat? Delta=8, x=1.1
from marg2 import *
S=start(8.);De=8.;x=1.1
from scipy.optimize import brentq
rr=brentq(lambda r:xBF(r,8.)-x,1,2);S=goto(S,8.,8.,rr,L=1e20);i=S.info();print('marginal: r=%.8f x=%.8f phi0=%.8f u=%.8f'%(i['r'],i['x'],i['phi0'],i['u']))
L=Lib('libd.so');L.setp(8,'1.1',1e-13)
# tuned line: fix u, bisect phi0 between node (-1) and not node with geometry open
def tuned(u,pa,pb):
    ps=np.linspace(pa,pb,400);c=[L.cls(p,u*De) for p in ps];o=[]
    for k in range(399):
        if c[k]!=c[k+1] and 0 not in (c[k],c[k+1]):
            a,b=ps[k],ps[k+1];ca=c[k]
            for _ in range(60):
                m=(a+b)/2
                if L.cls(m,u*De)==ca:a=m
                else:b=m
            t=L.traj(a,u*De);j=np.argmin(t[:,2]);w=np.abs(t[:,2])/t[:,1];o.append((a,t[j,2],t[j,1],t[j,0],t[j,6]))
    return o
for u in [.809,.811,.813,.814,.815,.8155,.816,.8162,.8164,.8166,.8168,.8170,.8172,.818,.82]:
    for a in tuned(u,.2075,.2135): print('u=%.5f phi0=%.10f  Pmin=%.3e R(Pmin)=%.5f s=%.2f phi=%.3e'%((u,)+a))
print('zoom towards the marginal point');um=i['u'];pm=i['phi0'];pr=.20935;du0=um-.816


for d in np.geomspace(8e-4,1e-10,22):
    u=um-d;a,b=.2079,.2115
    ca,cb=L.cls(a,u*De),L.cls(b,u*De)
    if ca==1 or cb!=1: print(d,'bracket',ca,cb);continue
    for _ in range(70):
        m=(a+b)/2;c=L.cls(m,u*De)
        if c==1:b=m
        else:a=m;ca=c
    t=L.traj(a,u*De);w=np.abs(t[:,2])/t[:,1]+t[:,6]**2+t[:,7]**2;j=np.argmin(np.where(t[:,2]>0,t[:,2],9));r=t[j,1]
    nu=np.sqrt(max(0,-(.25+40*r**2/(1+6*r**2)-(8.8*r)**2*(1+3*r**2)/(1+6*r**2)**2)))
    print('um-u=%.2e pm-phi0=%+.3e side=%d Pmin=%.3e R=%.5f nu_i=%.4f nu_i ln(1/Pmin)/pi=%.3f'%(d,pm-a,ca,t[j,2],r,nu,nu*np.log(1/abs(t[j,2]))/np.pi))
