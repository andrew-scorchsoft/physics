# two scalars, n=3 and 2, neutral/charged, full 2x2 Jacobi matrix; fixed J1,J2; index=zeros of det Psi
import numpy as np
from scipy.integrate import solve_ivp
from flow import bound
def shoot(P,ph,Q=0.,t1=-9.):
    n=P['n'];d=n+1;s=P['s'];V=P['V'];g=P['g'];H=P['H'];k=P['k'];c4=P['c']
    N=d*(d-1)
    def U(p):return -N*np.cosh(g[0]*p[0])*np.cosh(g[1]*p[1])+.5*(m[0]*p[0]**2+m[1]*p[1]**2)+c4*p[0]**2*p[1]
    m=[N*g[i]**2-s[i]*(d-s[i]) for i in (0,1)]
    def U1(p):
        a,b=g[0]*p[0],g[1]*p[1];return np.array([-N*g[0]*np.sinh(a)*np.cosh(b)+m[0]*p[0]+2*c4*p[0]*p[1],-N*g[1]*np.cosh(a)*np.sinh(b)+m[1]*p[1]+c4*p[0]**2])
    def U2(p):
        a,b=g[0]*p[0],g[1]*p[1];o=-N*g[0]*g[1]*np.sinh(a)*np.sinh(b)+2*c4*p[0]
        return np.array([[-N*g[0]**2*np.cosh(a)*np.cosh(b)+m[0]+2*c4*p[1],o],[o,-N*g[1]**2*np.cosh(a)*np.cosh(b)+m[1]]])
    K=lambda p:np.exp(k@p)
    F=lambda t:Q*Q*np.exp(2*n*t)/2
    ph=np.array(ph,float);X=U(ph)+F(0)*K(ph)
    if X>=0:return None
    X1=U1(ph)+F(0)*K(ph)*k;X2=U2(ph)+F(0)*K(ph)*np.outer(k,k);e=n*X1/X;C=-X/n;dl=1e-7
    y0=np.concatenate([ph-dl*e,e,[C*dl,-dl*e@e/(2*n),C],np.eye(2).ravel(),(n/X*(X2-np.outer(e,e)*X/n**2)).ravel()])
    def rhs(t,y):
        p,e,h,l,C=y[:2],y[2:4],y[4],y[5],y[6];z=y[7:11].reshape(2,2);zt=y[11:].reshape(2,2);x=U(p)+F(t)*K(p);x1=U1(p)+F(t)*K(p)*k
        x2=U2(p)+F(t)*K(p)*np.outer(k,k);et=(x1-e*x/n)/h
        ztt=(-x/n*zt+(x2-np.outer(e,e)*x/n**2)@z)/h-(np.outer(e,et)+np.outer(et,e))@z/n
        return np.concatenate([e,et,[(d+e@e/(2*n))*h+x/n,e@e/(2*n),-2*F(t)*np.exp(-d*t-l)*K(p)],zt.ravel(),ztt.ravel()])
    dt=lambda t,y:np.linalg.det(y[7:11].reshape(2,2));bl=lambda t,y:25-abs(y[:4]).max();bl.terminal=True
    try:S=solve_ivp(rhs,[-dl,t1],y0,method='LSODA',rtol=1e-10,atol=1e-13,events=[dt,bl])
    except Exception:return None
    if S.status!=0:return None
    y=S.y[:,-1];s=np.array(s);q0=np.exp(y[5]-(y[2:4]**2/(4*n*s)).sum())
    J=((d-s)*y[:2]-y[2:4])/(d-2*s)*np.exp(-s*t1)
    return dict(J=J,C0=y[6]*q0,Ch=C*q0,H=y[6]/C,vB2=C*q0*q0/(2*n),neg=len(S.t_events[0]),y=y)
rng=np.random.default_rng(3);R=[];un=uv=0
import time;T0=time.time()
while time.time()-T0<75:
    n=int(rng.integers(2,4));P=dict(n=n,s=[1.,rng.uniform(.8,1.2)] if n==2 else [1.,rng.uniform(1.,1.6)],g=rng.uniform(.3,1.1,2),k=rng.uniform(-1.5,1.5,2),c=rng.uniform(-.3,.3),V=0,H=0)
    ph=rng.uniform(-3,3,2);Q=rng.choice([0.,1.,2.]);o=shoot(P,ph,Q)
    if o is None:continue
    h=1e-3;D=[]
    for i in (0,1):
        v=np.eye(2)[i]*h;a,b=shoot(P,ph+v,Q),shoot(P,ph-v,Q)
        if a is None or b is None:break
        D.append(((a['J']-b['J'])/(2*h),np.log(a['C0']/b['C0'])/(2*h)))
    if len(D)<2:continue
    # find dphi_h with dJ_i = s_i J_i dlam
    v=np.linalg.solve(np.array([D[0][0],D[1][0]]).T,np.array(P['s'])*o['J']);cs=(1-(v[0]*D[0][1]+v[1]*D[1][1]))/n
    S=(1-cs)*o['H'];b=float(bound(n,S))
    if o['neg']:un+=1;uv+=o['vB2']<b-1e-6;continue
    R.append((o['vB2']-b,o['vB2']/b if b else 9,n,o['H'],cs,o['vB2'],b,n*S-(n-1)))
R=np.array(R);print('two scalars: stable',len(R),'min vB2-U',R[:,0].min(),'min ratio',R[:,1].min(),'min a*d',R[:,7].min(),'| unstable',un,'violating',uv)
print(np.round(R[np.argsort(R[:,1])][:4],4))
