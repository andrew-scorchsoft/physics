from thr import *
import glob
from scipy.optimize import least_squares
fs=sorted(glob.glob('s_P112_0*.npz'))[3:]; T=[]
import io,contextlib
for f in fs:
    P,u,a,q2,z=load(f); g=rings(P,u,q2); d=np.log(g['rA']); L=np.log(g['lap']); s=np.gradient(d,L); m=(g['lap']<.3)&(g['lap']>g['lap'][0]*20); i=np.where(m)[0][np.argmin(s[m])]; T.append((a,g['lap'][0],g['rA'][i],g['F'][i]))
T=np.array(T); np.save('ext112.npy',T); a,l,r,F=T.T
for n in (5,6,8,10):
    for nm,y,g0 in (('a',a,23.),('r',r,2.35)):
        x=-np.log(l); s=slice(-n,None)
        p=least_squares(lambda p:p[0]-p[1]*np.exp(-p[2]*(x[s]-x[-1]))-y[s],(g0,g0-y[-1],.1)); 
        # sinh form: (nu/sinh(nu x'))^2 like: r=r*+nu2-ish; generic BKT continued: y=y0+A nu^2 coth... use y=y0 - A (nu/sinh(nu(x+x0)))^2
        q=least_squares(lambda p:p[0]-p[1]*(p[2]/np.sinh(p[2]*(x[s]+p[3])))**2-y[s],(g0,(g0-y[-1])*900,.1,3.),x_scale=(.1,100,.1,3)); print(n,nm,'exp',p.x.round(4),'%.1e'%np.abs(p.fun).max(),'| sinh',q.x.round(4),'%.1e'%np.abs(q.fun).max())
