import sys;sys.path.insert(0,'code')
import numpy as np,glob,itertools
from form import Kof,assemble,ricci
from scipy.interpolate import CubicSpline
from scipy.optimize import least_squares
fs=sorted(glob.glob('m_20_64_*.npz'),reverse=True);D=[np.load(f) for f in fs];qs=np.array([float(d['q'])/2 for d in D]);y=D[0]['y'];o=np.argsort(qs)
x,k=np.loadtxt('pub_v3.txt').T;m=(x>=qs.min()-1e-9);x=x[m];l=np.log(k[m]);g=np.sin(np.pi*np.arange(151)/300)**2;g=g[(g>.6)&(g<.85)]
def curve(fn):
    G=np.array([np.log(np.interp(g,y,fn(d['s'],float(d['q'])))) for d in D]);return CubicSpline(qs[o],G[o])(x).max(1)
def F(par,which='ty'):
    m2,p,n,ge=par
    def fn(s,q):
        f2=s[10];gr0=s[8];phi=np.sqrt(f2);f1=y**2*(2-y**2);w=f1**(p/2-1)
        # grad: (d(phi w)/dy)^2 g^yy ; g^yy = gr0/phi'^2
        dphi=np.gradient(phi,y);gyy=np.where(abs(dphi)>1e-6,gr0/dphi**2,np.nan);gyy=np.interp(y,y[np.isfinite(gyy)],gyy[np.isfinite(gyy)])
        T,Y,X=ricci(s[7]*ge,gyy*np.gradient(phi*w,y)**2,s[9]*w**2,f2*w**2,m2,n);return assemble(which,s[{'ty':0,'tx':1,'yx':3,'xp':5}[which]],T,Y,X)
    return curve(fn)-l
r=F([4,4,2,1]);print('claimed: rms %.5f max %.5f'%(np.sqrt((r**2).mean()),abs(r).max()))
for st in([4,4,2,1],[1,3,1.5,1],[-2,2,2,1]):
    for w in('ty','tx','yx','xp'):
        try:
            z=least_squares(lambda p:F(p,w),st,x_scale=[1,1,.3,.1],max_nfev=60);print('free fit',w,'start',st,'m2,p,n,Maxw =',np.round(z.x,3),'rms %.5f'%np.sqrt((z.fun**2).mean()),flush=True)
        except Exception as e: print(w,st,'err',str(e)[:60])
