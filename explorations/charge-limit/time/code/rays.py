# Null rays in a static solution = geodesics of the optical metric. Do characteristics launched from the boundary cross?
import os,sys; os.environ['OMP_NUM_THREADS']='1'; os.environ['OPENBLAS_NUM_THREADS']='1'
H='../heavy/'; sys.path.insert(0,H)
import numpy as np,pickle
from scipy.interpolate import RectBivariateSpline
from scipy.integrate import solve_ivp
from fd2 import G2
def load(f):
    d=pickle.load(open(H+f,'rb')); g=G2(d['nt'],d['y'],d.get('De',8.),d.get('q',8.),d.get('al',1.5)); return d,g
class Opt:
    def __init__(s,f):
        d,g=load(f); s.a=d['a']; U=d['U']; i=slice(1,-1); x=np.log(g.R[i]); th=g.th[::-1]           # th ascending: 0+..pi/2
        o=np.argsort(x); x=x[o]; W=[]
        for k in(0,1,2,3):
            V=U[i][o][:,::-1,k]; W.append(np.concatenate([V[:,:5][:,::-1],V],1))  # even reflection about the axis
        T=np.r_[-th[:5][::-1],th]
        s.sp=[RectBivariateSpline(x,T,w,kx=5,ky=5) for w in W]; s.x0,s.x1=x[0],x[-1]
        s.Phi=RectBivariateSpline(x,T,np.concatenate([(U[i][o][:,::-1,6])[:,:5][:,::-1],U[i][o][:,::-1,6]],1),kx=3,ky=3)
        s.xs,s.T=x,T
    def h(s,r,Z):   # inverse optical metric (Cartesian r,Z) 
        R=np.hypot(r,Z); th=np.arctan2(r,Z); x=np.clip(np.log(R),s.x0,s.x1); c=np.abs(th)
        Q0,Q1,Q2,Q3=[q.ev(x,c) for q in s.sp]
        a,b,m=Q1/Q0,Q2/Q0,Q3*np.sin(th)/Q0; D=a*b-m*m; A,B,M=b/D,a/D,-m/D  # inverse in (e_R,e_th)
        S,C=r/R,Z/R   # e_R=(S,C), e_th=(C,-S)
        return A*S*S+B*C*C+2*M*S*C, A*C*C+B*S*S-2*M*S*C, A*S*C-B*S*C+M*(C*C-S*S)
    def rhs(s,t,y):
        n=len(y)//4; r,Z,p,q=y.reshape(4,n); e=1e-5*np.maximum(np.hypot(r,Z),1e-3)
        H=lambda r,Z:(lambda h:.5*(h[0]*p*p+h[1]*q*q)+h[2]*p*q)(s.h(r,Z))
        hr,hz,hm=s.h(r,Z)
        return np.concatenate([hr*p+hm*q,hz*q+hm*p,-(H(r+e,Z)-H(r-e,Z))/2/e,-(H(r,Z+e)-H(r,Z-e))/2/e])
    def trace(s,r0,c,T,te=None,rtol=1e-9):  # rays from the boundary at r0, direction away from the virtual apex (0,-c)
        Z0=1e-3*np.ones_like(r0); hr,hz,hm=s.h(r0,Z0); u=np.array([r0,c+0*r0])/np.hypot(r0,c) 
        D=hr*hz-hm**2; gr,gz,gm=hz/D,hr/D,-hm/D; p=gr*u[0]+gm*u[1]; q=gz*u[1]+gm*u[0]; N=np.sqrt(p*u[0]+q*u[1])
        return solve_ivp(s.rhs,(0,T),np.concatenate([r0,Z0,p/N,q/N]),rtol=rtol,atol=1e-11,t_eval=te,method='DOP853')
if __name__=='__main__':
    for f in sys.argv[1:]:
        s=Opt(f); Zz=np.exp(np.linspace(np.log(.3),np.log(8),400)); h=s.h(1e-6+0*Zz,Zz); n=np.sqrt(1/h[1]); 
        print(f,'a=%.4f'%s.a,'max light slowing on axis dt/dZ=%.2f at Z=%.3f'%(n.max(),Zz[n.argmax()]),flush=True)
        te=np.linspace(0,60,3001)
        for c in(.02,.1,.3,1.,3.,1e3):
            e=1e-3*c if c<1 else 1e-3; r0=np.array([0.,e]); r0[0]=1e-9; k=s.trace(np.array([e]),c,60.,te); r,Z=k.y[0],k.y[1]
            j=np.where(r<0)[0]; m=np.argmax(r[:j[0]] if len(j) else r)
            print('  c=%g near-axis ray: '%c,('meets axis at Z=%.3f t=%.2f, widest before at Z=%.3f'%(Z[j[0]],k.t[j[0]],Z[m])) if len(j) else 'no crossing to Z=%.2f, r/r0=%.3g'%(Z[-1],r[-1]/e),flush=True)
