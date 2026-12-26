import numpy as np, sympy as sp
from scipy.integrate import solve_ivp
from fam import rhs
x,V,Y,Z,X,k=sp.symbols('x V Y Z X k')
r2=sp.exp(2*x); v=r2*V;y=r2*Y;z=r2*Z
E=1/(1-2*v);w=y+z;g=(v+y)*E;q=sp.sqrt(1-2*v)
f=sp.Matrix([Z-3*V, -(Y+Z)*g, -k*(Y+Z)*g, -g**2-(4*v+2*y)*E+X*(3-g-w*E)+k*X*(g-X)])
U=sp.Matrix([V,Y,Z,X]); D=sp.Matrix(sp.symbols('d0:4'))
n=(v+y)/q; a=(1+y-v)/q; J=X*w/(g-X)
K=(2*y+n**2-2*a*n)/(n*q)-a*J/(n*q**2)
Kd=(K.diff(V)*D[0]+K.diff(Y)*D[1]+K.diff(Z)*D[2]+K.diff(X)*D[3])
out=sp.lambdify((x,U,D,k),[a,n,K,Kd,v,y,z,X]+[r2*D[0],r2*D[1],r2*D[2]],'numpy',cse=True)
def star(t,s,dx=-3,n_=1500,tol=1e-12,trim=True):
    """linear star, central ratio t=p_c/eps_c, gauge eps0 fixed (delta eps0=0) """
    k0=1/s; x0=np.log(np.sqrt(s))+dx
    # delta at fixed eps0 : dp=1, deps=k0
    r2=np.exp(2*x0)
    def u_(e,p):
        Y1=-e*e/6-2*e*p/3-p*p/2; Z1=k0*Y1; return np.array([e/3+Z1/5*r2,p+Y1*r2,e+Z1*r2,3/k0-(e*k0+12*e-3*k0*p+18*p)/(15*k0)*r2])
    du=(u_(1+k0*1e-3,t+1e-3)-u_(1-k0*1e-3,t-1e-3))/2e-3
    u0=[*u_(1.,t),*du]
    e1=lambda x,u,*a:u[1]; e1.terminal=True
    e2=lambda x,u,*a:u[3]; e2.terminal=True
    S=solve_ivp(lambda x,u:rhs(x,u[:4],u[4:],k0),(x0,60),u0,method='DOP853',rtol=tol,atol=1e-14,events=[e1,e2],dense_output=True,max_step=.1)
    xs=np.linspace(x0,S.t[-1],n_)
    if trim: xs=xs[(xs>x0+1.0)&(xs<S.t[-1]-1e-9)]
    a,n,K,dK,v,y,z,X,dv,dy,dz=out(xs,S.sol(xs)[:4],S.sol(xs)[4:],k0)
    q=np.sqrt(1-2*v);g=n/q;w=y+z
    da=(dy+g*dv)/q; dq=-dv/q; dn=da-dq; dm=dK*n*n+2*K*n*dn
    ap=2*y-n*n; qp=-(z-v); np_=ap-qp; zp=q*(2*z-k0*w*g); R=n*n/a*((1+2*y)*K*K+(1-2*n*n)*K+2)  # tau derivs
    W=ap*dq-qp*da
    # m as function on surface (a,q): m_a|q , m_n|a=H = -m_q
    ma=(R*dq-qp*dm)/W; H=-(ap*dm-R*da)/W
    Za=(zp*dq-qp*dz)/W; Zq=(ap*dz-zp*da)/W
    return dict(x=xs-xs[-1],a=a,n=n,K=K,q=q,v=v,y=y,z=z,X=X,g=g,w=w,da=da,dq=dq,dn=dn,dm=dm,dv=dv,dy=dy,dz=dz,ap=ap,qp=qp,np=np_,zp=zp,R=R,W=W,ma=ma,H=H,Za=Za,Zq=Zq,end='X' if len(S.t_events[1]) else 'y',k0=k0,s=s)
SS=[1e-3,.01,.03,.1,.2,1/3,.5,.6,.8,1]
TT=[.02,.1,.2,.3,.4,.5,.6,.7,.8,.9,.95,.999]
