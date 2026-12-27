# second discretisation: 4th-order collocation boundary-value solver (scipy solve_bvp), no shooting. params p=(y0, ln b0)
import numpy as np
from scipy.integrate import solve_bvp
from sh import shoot
EPS=1e-3
def eos(y,B,h):
    k=np.sqrt(np.maximum(y*y-h*h,0)); 
    with np.errstate(all='ignore'):
        I=np.where(k>0.05*max(h,1e-9),(y*k*(2*y*y-5*h*h)+(3*h**4*np.log((y+k)/h) if h>0 else 0))/8,0) if h>0 else y**4/4
        if h>0:
            u=k/h; I=np.where(k>0.05*h,I,h**4*(u**5/5-u**7/14+u**9/24-5*u**11/176))
    return B*I,B*(k**3*y-I),B*k**3
def rhs(B,h):
    def f(x,v,p):
        A,Bp,C,Hp=v[4:]; ia=np.exp(-v[0]); ib2=np.exp(-2*v[1]); y=v[3]*ia; P,R,n=eos(y,B,h); e1=y*y*ib2; e2=(Hp*ia)**2
        a2=.75*P+.25*R+e1+3-ib2-A*C-A*Bp+e2; b2=.25*(P-R)+e1+3-Bp*C-ib2-A*Bp-e2; c2=.25*(P-R)-e1+3-Bp*C-A*C-e2
        return np.array([A,Bp,C,Hp,a2-A*A,b2-Bp**2,c2-C*C,.25*n/ia+Hp*(A-Bp-C)])
    return f
def ax(p,B,h,x):
    y0,lb=p; P,R,n=eos(np.array(y0),B,h); ib2=np.exp(-2*lb); e1=y0*y0*ib2
    a2=(.75*P+.25*R+e1+3-ib2)/2; b2=(.25*(P-R)+e1+3-ib2)/2; c6=.25*(P-R)-e1+3-a2-b2; H2=n/8
    return np.array([a2*x*x/2,lb+b2*x*x/2,np.log(x)+c6*x*x/6,y0+H2*x*x/2,a2*x,b2*x,1/x+c6*x/3,H2*x])
def solve(B,h,x,v,p,fix,val,tol=1e-8,nmax=40000):
    def bc(va,vb,p):
        r=va-ax(p,B,h,EPS); r[6]*=EPS
        a=(vb[3]+vb[7])*np.exp(vb[2]-vb[0]); g=vb[2]-vb[1]
        c=dict(a=np.log(abs(a)/val) if fix=='a' else 0,b0=p[1]-np.log(val) if fix=='b0' else 0,y0=p[0]-val if fix=='y0' else 0)[fix]
        return np.r_[r,g,c]
    s=solve_bvp(rhs(B,h),bc,x,v,p=p,tol=tol,max_nodes=nmax,bc_tol=1e-10); return s
def info(s,B,h):
    v=s.y; x=s.x; y=v[3]*np.exp(-v[0]); vv=rhs(B,h)(x,v,s.p); A,Bp,C=v[4:7]; ib2=np.exp(-2*v[1])
    a2=vv[4]+A*A;b2=vv[5]+Bp**2;c2=vv[6]+C*C
    K=4*a2**2+4*b2**2+4*c2**2+8*(Bp-A)**2*ib2+4*(ib2+A*Bp)**2+4*Bp**2*C**2+4*A*A*C*C
    P,R,n=eos(y,B,h); xx=-P-2*y*y*ib2-6+2*Bp*C+2*ib2+2*A*C+2*A*Bp+2*(v[7]*np.exp(-v[0]))**2
    sc=np.abs(6+2*Bp*C); sx=2*v[3]*v[7]*np.exp(-2*v[0])+Bp-A
    return dict(ok=s.success,a=(v[3,-1]+v[7,-1])*np.exp(v[2,-1]-v[0,-1]),b0=np.exp(s.p[1]),y0=s.p[0],K0=K[0],Kmax=K.max(),xK=x[K.argmax()],xedge=x[y>h].max() if (y>h).any() else -1,ymin=y[x<(x[y>h].max() if (y>h).any() else 1)].min(),nodes=len(x),xx=np.abs(xx/sc).max(),sx=np.abs(sx).max())
def from_shoot(y0,b0,B,h,xcut):
    r=shoot(y0,b0,B,h,prof=True); p=r['prof']; p=p[np.unique(p[:,0],return_index=True)[1]]; p=p[p[:,0]<xcut]
    x=np.r_[EPS,p[p[:,0]>EPS*1.5,0]]; v=np.c_[ax((y0,np.log(b0)),B,h,EPS),p[p[:,0]>EPS*1.5,1:9].T]
    return x,v,np.array([y0,np.log(b0)])
