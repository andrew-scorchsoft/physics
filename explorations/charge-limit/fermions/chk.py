# check of the fold with the boundary-value solver: a(b0) along the vacuum branch, h=0.5
import warnings; warnings.filterwarnings('ignore')
from cont import *; import sys
from arc import trace
h=float(sys.argv[1])
for B in map(float,sys.argv[2].split(',')):
    r=[r for r in trace(h,B,verb=False,amax=.7,tmax=10) if r][-1]
    x,v,p=from_shoot(r['y0'],r['b0'],B,h,max(r['xedge'],1)+8); y=r['y0']; s=solve(B,h,x,v,p,'y0',y,1e-6); L=[]; 
    while y<1.2:
        j=info(s,B,h); L.append((j['a'],j['b0'],y,j['K0'],j['xedge'])); y+=.02
        x,v=thin(*regrid(s.x,s.y,max(j['xedge'],1)+8)); s2=solve(B,h,x,v,s.p,'y0',y,1e-6)
        if not s2.success or j['a']>6: break
        s=s2
    L=np.array(L); i=L[:,0].argmax(); print('h',h,'B',B,'BVP: max a %.5f at b0 %.4f y0 %.3f K0 %.4g ; fold %s ; last a %.4f'%(*L[i,:4],i<len(L)-1,L[-1,0]),flush=True)
