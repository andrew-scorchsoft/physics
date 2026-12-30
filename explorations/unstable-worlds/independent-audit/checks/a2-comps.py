"""Topology of Sigma=0: sign regions on a fine log grid + traced components."""
import numpy as np
from scipy import ndimage
from scan import trace
g=np.linspace(-2.3,2.3,2601); X,Y=np.meshgrid(np.exp(g),np.exp(g),indexing='ij')
a,b,c=1/X,1/Y,1.; e1=a+b+c;e2=a*b+a*c+b*c;e3=a*b*c
Z=-(e1**2-4*e2)*(5*e1**3-22*e1*e2)**2/9-4/9*e1*(19*e1**2-80*e2)*(5*e1**2-22*e2)*e3+12*(-15*e1**2+64*e2)*e3**2
for sg in (1,-1):
    l,n=ndimage.label(sg*Z>0); print('sign',sg,'regions',n)
    for k in range(1,n+1):
        i,j=np.where(l==k); print('   size',len(i),'s1 in (%.3f,%.3f) s2 in (%.3f,%.3f)'%(np.exp(g[i.min()]),np.exp(g[i.max()]),np.exp(g[j.min()]),np.exp(g[j.max()])))
idx=lambda x:np.argmin(abs(g-np.log(x)))
l,n=ndimage.label(Z>0); m,_=ndimage.label(Z<0)
for s in (0.15,1,1.9,2.1,3,3.9,4.1,4.5,4.7): print('diag s=',s,'pos-region',l[idx(s),idx(s)],'neg-region',m[idx(s),idx(s)])
for s0 in ((2,2),(4,4),(4.626845894,4.626845894),(2.8773649848,6.6533141223)):
    P=trace(s0,h=0.003,maxn=20000); d=np.diff(np.sign(P[:,0]-P[:,1]))
    print('trace from',s0,'n',len(P),'closed',np.linalg.norm(np.log(P[-1]/P[0]))<.01,'s1',P[:,0].min(),P[:,0].max(),'s2',P[:,1].min(),P[:,1].max(),'diag',P[:-1][d!=0].tolist())
    near=lambda q: np.abs(np.log(P/np.array(q))).max(1).min()
    print('    distance to (2,2),(1/2,1),(1,1/2),(4,4),p1,p2:',[round(float(near(q)),4) for q in ((2,2),(.5,1),(1,.5),(4,4),(2.87736,6.65331),(3.55091,6.34568))])
