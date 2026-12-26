# most general universal linear kernel, actual disc geometry
import numpy as np
from c1 import *
from scipy.optimize import lsq_linear
ph=(np.arange(96)+.5)/96*np.pi
G=build(); keys=list(G)
edges=np.linspace(np.log(.15),np.log(120),13)
def basis(d): # hat functions in ln d, times 1/d : force per unit mass
    x=np.log(d); dx=edges[1]-edges[0]
    return np.stack([np.clip(1-abs(x-e)/dx,0,1) if 0<k<len(edges)-1 else (np.clip(1-(x-e)/dx,0,1) if k==0 else np.clip(1+(x-e)/dx,0,1)) for k,e in enumerate(edges)],-1)/d[...,None]
rows=[];
for g in keys:
    a=np.array(R[g]);t=T[g];r=a[:,0];Rd=t['Rd']; h=.2*Rd**.63 # thickness
    s=np.linspace(0.02,1,60)**1.5*max(8*Rd,2.5*r.max()); ds=np.gradient(s)
    disk=np.interp(s,r,a[:,6],left=a[0,6],right=0); disk=np.where(s>r.max(),a[-1,6]*np.exp(-(s-r.max())/Rd),disk)
    bul=np.interp(s,r,a[:,7],left=a[0,7],right=0)
    mst=(.5*disk+.7*bul)*2*np.pi*s*ds; mst*=G[g]['Ms']/mst.sum()
    RH=max(t['RHI'],2*Rd); hg=RH/2.5; mg=np.exp(-(s/hg)-.0)*s*ds*(1-np.exp(-s/(.3*hg))); mg*=G[g]['Mg']/mg.sum()
    sel=np.where(G[g]['far'])[0]
    if len(sel)==0: continue
    sel=sel[np.unique(np.linspace(0,len(sel)-1,min(6,len(sel))).astype(int))]
    for j in sel:
        d=np.sqrt(r[j]**2+s[:,None]**2-2*r[j]*s[:,None]*np.cos(ph)+h**2)
        K=(basis(d)*((r[j]-s[:,None]*np.cos(ph))/d)[...,None]).mean(1) # s x nb
        rows.append((g,r[j],G[g]['gx'][j],G[g]['gn'][j],G[g]['go'][j],mst@K,mg@K,G[g]['M'],1/len(sel)))
gn=np.array([q[3] for q in rows]);go=np.array([q[4] for q in rows]);gx=np.array([q[2] for q in rows]);r=np.array([q[1] for q in rows])
Ks=np.array([q[5] for q in rows]);Kg=np.array([q[6] for q in rows]);M=np.array([q[7] for q in rows]);w=np.sqrt([q[8] for q in rows])
def rep(name,pred):
    tot=np.maximum(gn+pred,1e-3*go); z=np.log10(go/tot); W=w**2
    sl=np.sum(W*(np.log10(M)-np.average(np.log10(M),weights=W))*z)/np.sum(W*(np.log10(M)-np.average(np.log10(M),weights=W))**2)
    print('%-34s rms log g_obs/g_pred %.3f  slope vs logM %+.3f'%(name,np.sqrt(np.average(z**2,weights=W)),sl))
def fit(A,name):
    # IRLS toward log residuals: minimise (pred_tot-go)/sqrt(pred*go)
    sc=np.abs(A).max(0)+1e-30;A=A/sc
    def full(c): return A@c
    from scipy.optimize import least_squares
    c0=lsq_linear(A*(w/go)[:,None],gx*w/go,bounds=(0,np.inf)).x
    best=None
    f=lambda c:w*np.log(np.logaddexp(0,(gn+A@c)/go*20)/20+1e-6)
    for start in (c0,c0*3+1e-3):
        s=least_squares(f,start,max_nfev=200)
        if best is None or s.cost<best.cost: best=s
    rep(name,A@best.x)
rep('Newton only',0*gx)
a0=3700.
rep('RAR 1 param',gn/(1-np.exp(-np.sqrt(gn/a0)))-gn)
fit((G and np.sqrt(M)/r)[:,None],'sqrt(M)/r, 1 par')
fit((M/r)[:,None],'M/r, 1 par')
fit(Ks+Kg,'any linear kernel, all baryons')
fit(Ks,'any linear kernel, stars only')
fit(Kg,'any linear kernel, gas only')
fit(np.c_[Ks,Kg],'separate kernels stars, gas')
fit(np.c_[Ks+Kg,np.ones_like(r),r],'any linear + universal A+Br')
