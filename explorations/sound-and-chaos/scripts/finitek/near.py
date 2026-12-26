"""random perturbations of the smooth near-optimal joint-stable states: finite-k thresholds?"""
import numpy as np,sys,time
from prof import fun,thermo
from fk import BG
clean=lambda d:np.where(abs(d)<1e-6,1e-6,d)
from fast import fdet
rng=np.random.default_rng(1);T=float(sys.argv[1]);t0=time.time()
base={1.:dict(um=1.703,l1=-4.155,D=2.,l2=-.587,wd=.127,tail=3e-3,frac=.473,lq=-2.758,p=8.),2.:dict(um=2.037,l1=-4.686,D=2.,l2=-.5,wd=.127,tail=3e-3,frac=.483,lq=-3.122,p=8.)}
tab={};lo={1.:(9,),2.:(9,)};mn=9;zz=[]
while time.time()-t0<T:
    xi=float(rng.choice([1.,2.]));kw=dict(base[xi])
    s=.25
    for a in('um','wd','p'):kw[a]*=np.exp(s*rng.normal())
    for a in('l1','l2','lq'):kw[a]+=s*rng.normal()
    kw['tail']*=np.exp(rng.normal());kw['frac']=np.clip(kw['frac']+.1*rng.normal(),.02,.98)
    F=fun(xi,**kw);l0=-12.;e,g,v,x=thermo(F,l0,3000)
    if g is None or abs(g)<.01:continue
    b=BG(F,l0,20001);b.setup(N1=1800,N2=300,tauh=11);kc=np.exp(-kw['lq']);ks=np.exp(np.linspace(np.log(1e-5*kc),np.log(50*kc),26));dt=clean(fdet(b,ks))
    nc=int((dt[1:]*dt[:-1]<0).sum());key=(('ok' if g>0 else 'Tneg'),nc);tab[key]=tab.get(key,0)+1
    if g>0 and v<lo[xi][0]:lo[xi]=(v,g,nc,float(b.logq(0.)),np.trapezoid(2*np.sqrt(F(b.g)[0]),b.g),kw)
print(tab);print(lo)
