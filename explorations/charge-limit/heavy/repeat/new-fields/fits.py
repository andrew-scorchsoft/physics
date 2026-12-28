import sys,glob
from thr import *
from meas import meas
from scipy.optimize import least_squares
fs=sys.argv[1:]; G=[flat(f) for f in fs]; M=[meas(f) for f in fs]; L=-np.log([m['red'] for m in M]); r=np.array([g['r'] for g in G]); a=np.array([g['a'] for g in G]); o=L.argsort(); L,r,a=L[o],r[o],a[o]
np.savez('fit_%s.npz'%fs[-1][2:-8],L=L,r=r,a=a); print(np.c_[np.exp(-L),a,r])
mods={'inv2':(lambda p,L:p[0]-p[1]/(L+p[2])**2,3),'pow':(lambda p,L:p[0]-p[1]/(L/30+p[2])**np.abs(p[3]),4),'exp':(lambda p,L:p[0]-p[1]*np.exp(-abs(p[2])*L),3),'2exp':(lambda p,L:p[0]-p[1]*np.exp(-abs(p[2])*L)-p[3]*np.exp(-2*abs(p[2])*L),4)}
for y,ny in ((a,'a'),(r,'r')):
    for lo in (1e-7,1e-9,1e-11,1e-12):
        s=L>-np.log(lo)
        if s.sum()<5: continue
        for nm,(f,n) in mods.items():
            p0={'inv2':[y[-1]*1.05,300*y[-1]/18,5.],'pow':[y[-1]*1.05,y[-1]*.2,.3,2.],'exp':[y[-1]*1.03,y[-1],.06],'2exp':[y[-1]*1.03,y[-1],.06,.1]}[nm]
            q=least_squares(lambda p:(f(p,L[s])-y[s])*1e4,p0,x_scale=np.abs(p0),max_nfev=20000); print(ny,'<%.0e'%lo,s.sum(),nm,q.x.round(3),'rms %.1e'%(np.sqrt(np.mean(q.fun**2))*1e-4))
