import sys,json
from model import *
from scipy.optimize import least_squares, minimize
P=Pattern(); runs=json.load(open(HERE+'/runs.json'))
num=lambda n:int(''.join(ch for ch in n if ch.isdigit()))
D=np.array([r[1:] for r in runs]); RN=np.array([num(r[0]) for r in runs])
S0=D[:,0]*1e-3; DS=D[:,1]*1e-3; Y=D[:,[2,4,6]]; E=D[:,[3,5,7]]; M=(120,18,54)
grp=np.where(RN<=6302,0,np.where(RN<=6448,1,np.where(RN<=6787,2,3)))
# pendulum minus centre (mm), per group. Magnitudes from the kinks in fig 5a; directions from tilt drift & centring sets
OFF=np.array([[.007,-.005],[.0,-.006],[.003,-.027],[-.027,-.027]])
SG=np.unique(np.r_[np.arange(.040,.135,.001),np.geomspace(.135,3.3,110)])
EPS=(-.0008,.0004,.0016)
class Tab:
    """N and N2 at 3 overcuts, spline in ln s; per-harmonic geometry changes allowed"""
    def __init__(self,kern,ch={}):
        self.sp=[]
        for m in M:
            c=ch.get(m,{})
            q=np.array([P.torque(m,SG,kern,e,**c) for e in EPS]) # eps x 2 x s
            self.sp.append(CubicSpline(np.log(SG),np.moveaxis(q,2,0)))
    def __call__(self,i,s,eps,d2,der=False):
        q=self.sp[i](np.log(s)); t=(eps-EPS[1])/(EPS[2]-EPS[1]); 
        l=np.array([t*(t-1)/2,1-t*t,t*(t+1)/2]); n=np.tensordot(q,l,(1,0)); v=n[:,0]-d2*n[:,1]
        if not der: return v
        g=np.tensordot(self.sp[i](np.log(s),1),l,(1,0)); return v,(g[:,0]-d2*g[:,1])/s
class Fit:
    def __init__(self,base,prior=dict(s=(.00305,.0014),eps=(.0002,.0004),g=(1.,.0047),x=(0,.004),y=(0,.003)),off=OFF,mask=None,h=(0,1,2),dsfac=1.,extra=None,ra2=5.6e-5,norm120=1.,Yd=None):
        self.b=base; self.pr=np.array([prior[k] for k in('s','eps','g','x','y')],float); self.off=off
        self.mask=np.ones(len(S0),bool) if mask is None else mask; self.h=h; self.dsf=dsfac; self.ra2=ra2; self.n120=norm120;self.Y=Y if Yd is None else Yd
    def model(self,p,extra=(),amps=()):
        s=S0+p[0]; o=self.off[grp]-p[3:5]; d2=(o**2).sum(1)+self.ra2; out=[];dv=[]
        for i in range(3):
            v,g=self.b(i,s,p[1],d2,True)
            for T,a in zip(extra,amps):
                v1,g1=T(i,s,p[1],d2,True); v=v+a*v1; g=g+a*g1
            f=p[2]*(self.n120 if i==0 else 1.)
            out.append(v*f); dv.append(g*f)
        return np.array(out).T,np.array(dv).T
    def res(self,p,extra=(),amps=()):
        p=np.array(p,float); p[0]=np.clip(p[0],-.005,.03); v,g=self.model(p,extra,amps); r=(self.Y-v)/np.sqrt(E**2+(self.dsf*DS[:,None]*g)**2)
        return np.r_[r[self.mask][:,list(self.h)].ravel(),(p[:5]-self.pr[:,0])/self.pr[:,1]]
    def fit(self,extra=(),free=False,fix=(),p0=None):
        p0=self.pr[:,0].copy() if p0 is None else p0[:5]
        xs=np.r_[self.pr[:,1]]
        if free:
            f=lambda q:self.res(q[:5],extra,q[5:]); q0=np.r_[p0,free[0]]; xs=np.r_[xs,free[1]]
        else: f=lambda q:self.res(q,extra,fix); q0=p0
        return least_squares(f,q0,x_scale=xs,xtol=1e-9,ftol=1e-9,gtol=1e-9,max_nfev=200)
def show(r):
    C=np.linalg.inv(r.jac.T@r.jac); return round(2*r.cost,2),r.x.round(5).tolist(),np.sqrt(np.diag(C)).round(5).tolist()
