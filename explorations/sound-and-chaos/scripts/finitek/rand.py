"""random smooth states: E>0 and joint>0 -> any finite-k threshold?   also joint<0 -> threshold?"""
import numpy as np,sys,time
from prof import fun,thermo
from fk import BG
clean=lambda d:np.where(abs(d)<1e-6,1e-6,d)
from fast import fdet
rng=np.random.default_rng(int(sys.argv[1]));T=float(sys.argv[2]);t0=time.time()
tab={};bad=[];low=9
while time.time()-t0<T:
    xi=np.exp(rng.uniform(np.log(.1),np.log(6)));l0=-12.
    kw=dict(um=3*np.exp(rng.uniform(-2,.5)),l1=rng.uniform(-5.5,-.5),D=rng.uniform(1.6,2.4),wd=np.exp(rng.uniform(-2,0)),tail=np.exp(rng.uniform(-7,-.5)),frac=rng.uniform(0,1),lq=rng.uniform(-5.5,-.5),p=np.exp(rng.uniform(.4,2.3)))
    kw['l2']=rng.uniform(kw['l1'],.4)
    F=fun(xi,**kw);e,g,v,x=thermo(F,l0,3000)
    st='Eneg' if e<-1e-6 or g is None else ('ok' if g>.02 else ('Tneg' if g<-.02 else 'marg'))
    if st in('marg',) or (st=='Eneg' and rng.random()>.15):continue
    b=BG(F,l0,20001);b.setup(N1=1800,N2=300,tauh=11);qh=np.exp(b.logq(0.))
    ks=np.exp(np.linspace(np.log(1e-5*qh),np.log(max(30*qh,20*np.exp(-kw['l1']),20*np.exp(-kw['lq']))),22));dt=clean(fdet(b,ks))
    nc=int((dt[1:]*dt[:-1]<0).sum());tab[(st,nc)]=tab.get((st,nc),0)+1
    if st=='ok':low=min(low,v*(4+x)/3)
    if (st=='ok' and nc) or (st=='Tneg' and nc!=1):bad.append((st,nc,x,v,g,kw))
print(tab,'lowest vB2/RN among ok',low)
for z in bad[:12]:print(z)
