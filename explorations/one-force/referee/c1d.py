# most general universal linear kernel, actual disc geometry
import numpy as np
from c1 import *
from scipy.optimize import lsq_linear
ph=(np.arange(96)+.5)/96*np.pi
import sys
KM=float(sys.argv[1]);YD=float(sys.argv[2]);G=build(kmin=KM,Yd=YD,Yb=1.4*YD); keys=list(G)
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
    mst=(disk+1.4*bul)*2*np.pi*s*ds; mst*=G[g]['Ms']/mst.sum()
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

from scipy.optimize import least_squares
import sys
gal=np.array([q[0] for q in rows]); ug=np.unique(gal); fold={g:k%5 for k,g in enumerate(np.random.default_rng(5).permutation(ug))}; F=np.array([fold[g] for g in gal])
vg2=np.array([np.interp(q[1],np.array(R[q[0]])[:,0],np.sign(np.array(R[q[0]])[:,3])*np.array(R[q[0]])[:,3]**2)/q[1] for q in rows]); gst=gn-vg2
W=w**2; lm=np.log10(M); L=np.array([T[g]['L'] for g in gal])
def z_(p): return np.log10(go/np.maximum(gn+p,1e-3*go))
def fitc(A,tr,pos):
    f=lambda c:w[tr]*np.log(np.logaddexp(0,(gn[tr]+A[tr]@c)/go[tr]*20)/20+1e-6)
    lam=1e-3
    c0=lsq_linear(A[tr]*(w[tr]/go[tr])[:,None],gx[tr]*w[tr]/go[tr],bounds=(0,np.inf)).x+1e-6
    return least_squares(lambda c:np.r_[f(c),lam*c],c0,bounds=(0 if pos else -np.inf,np.inf),max_nfev=300).x
def sl(z):
    x=lm-np.average(lm,weights=W); return np.sum(W*x*z)/np.sum(W*x*x)
def go_(A,name,pos=True):
    A=A if A.ndim==2 else A[:,None]; A=A/np.sqrt((A**2).mean(0)+1e-30)*np.median(gx)
    al=np.ones(len(go),bool); p=A@fitc(A,al,pos); z=z_(p); zc=np.zeros(len(go))
    for k in range(5): zc[F==k]=z_(A@fitc(A,F!=k,pos))[F==k]
    print('%-40s pos=%d in-sample %.3f slope %+.3f | CV rms %.3f slope %+.3f'%(name,pos,np.sqrt(np.average(z**2,weights=W)),sl(z),np.sqrt(np.average(zc**2,weights=W)),sl(zc)))
print('points',len(go),'gal',len(ug))
go_(np.sqrt(M)/r,'sqrt(M)/r'); go_(M/r,'M/r'); go_(np.maximum(vg2,0),'k*g_gas (Bosma scaling, SPARC Vgas)'); go_(np.c_[np.maximum(vg2,0),np.maximum(gst,0)],'k1 g_gas + k2 g_star')
for pos in (True,False):
    go_(Ks+Kg,'linear kernel, all baryons',pos); go_(Ks,'linear, stars',pos); go_(Kg,'linear, gas',pos); go_(np.c_[Ks,Kg],'separate stars/gas kernels',pos); go_(np.c_[Ks+Kg,np.ones_like(r)],'linear all + universal const',pos)
