# large Delta: x_max end (nu=0) and first fold x_min; compare r at fixed x with dust limit
from full import *;from dust import r_dust
S0=goto(start(12.) if False else start(8.),8.,8.,1.0);z=S0
s=grid(8.,.978,.231,'f');z=s.solve(S0.interp(s),S0.q,0.,'nu',0.,maxit=25);De=8.;old=None
def step(old,S,De,d,mode,val,typ='f'):
    r=S.u[0][-1];s=grid(d,r*(De/d)**.0,S.u[3][0],typ);u=S.interp(s);x=S.q/De;nu=S.nu
    if old is not None: f=np.log(d/De)/np.log(De/old.De);u+=f*(u-old.interp(s));x+=f*(x-old.q/old.De);nu+=f*(nu-old.nu)
    return s.solve(u,x*d,nu,mode,val,maxit=15)
keep={}
lad=[8*1.04**k for k in range(0,83)]
for d in lad[1:]:
    k=step(old,z,De,d,'nu',0.)
    if k is None or (k.u[3]<-1e-8).any(): print('stop at',d);break
    old,z,De=z,k,d;i=z.info()
    if int(np.log(d/8)/np.log(1.04)+.5)%8==0: print('x_max: D=%.3f x=%.8f r=%.7f phi0=%.6f con=%.0e'%(d,i['x'],i['r'],i['phi0'],i['con']),flush=True)
