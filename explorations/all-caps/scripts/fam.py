import numpy as np, sympy as sp
from scipy.integrate import solve_ivp
x,V,Y,Z,X,k=sp.symbols('x V Y Z X k')
r2=sp.exp(2*x); v=r2*V;y=r2*Y;z=r2*Z
E=1/(1-2*v);w=y+z;g=(v+y)*E
f=sp.Matrix([Z-3*V, -(Y+Z)*g, -k*(Y+Z)*g, -g**2-(4*v+2*y)*E+X*(3-g-w*E)+k*X*(g-X)])
U=sp.Matrix([V,Y,Z,X]); D=sp.Matrix(sp.symbols('d0:4'))
rhs=sp.lambdify((x,U,D,k),[*f,*(f.jacobian(U)*D)],'numpy',cse=True)
# coordinates a,q,j
q=sp.sqrt(1-2*v);a=(1+y-v)/q
al=4*a-(1+a**2)/q-2*q
j=g*X*w/(g-X)/q-al
C=sp.Matrix([a,q,j]); 
fx=C.jacobian(U)*f+C.diff(x); dl=C.jacobian(U)*D
out=sp.lambdify((x,U,D,k),[*C,*fx,*dl,v,y,z,X,r2*D[2]],'numpy',cse=True)
def star(t,s,x0=-6,xm=60,ev=True,n=400,tol=1e-12):
    k0=1/s
    u0=[1/3.,t,1.,3*s, 0,1,0,0]
    e1=lambda x,u,*a:u[1]; e1.terminal=True
    e2=lambda x,u,*a:u[3]; e2.terminal=True
    # scale so that central region is Newtonian-small: 
    S=solve_ivp(lambda x,u:rhs(x,u[:4],u[4:],k0),(x0,xm),u0,method='DOP853',rtol=tol,atol=1e-300 if 0 else 1e-15,events=[e1,e2],dense_output=True)
    xs=np.linspace(x0,S.t[-1],n)
    o=np.array([np.broadcast_to(c,xs.shape) if np.ndim(c)<1 else c for c in out(xs,S.sol(xs)[:4],S.sol(xs)[4:],k0)])
    a,q,j,fa,fq,fj,da,dq,dj,v,y,z,X,dz=o
    W=fa*dq-fq*da           # det for graph over (a,q)
    h=(fa*dj-fj*da)/W       # j_q at fixed a
    return dict(dz=dz,x=xs,a=a,q=q,j=j,fa=fa,fq=fq,fj=fj,da=da,dq=dq,dj=dj,v=v,y=y,z=z,X=X,W=W,h=h,end='y' if len(S.t_events[0]) else ('X' if len(S.t_events[1]) else '-'),k0=k0)
if __name__=='__main__':
    for s in [1e-3,.01,.1,1/3,.6,1]:
        # x0 chosen so that r ~ small in natural units: r^2*eps ~ s
        for t in np.array([.02,.05,.1,.2,.3,.4,.5,.6,.7,.8,.9,.95,.99,.999])*s:
            R=star(t,s,x0=np.log(np.sqrt(s))-4)
            m=slice(20,-3)
            print('s=%.3f t/s=%.3f end %s C=%.5f x=%.2f  W sign [%.2e %.2e]  h/u min %.4f max %.4f  hn %.3e'%(s,t/s,R['end'],R['v'][-1],R['x'][-1],R['W'][m].min(),R['W'][m].max(),(R['h']/(1-R['q'])/(1+(R['j']/ (1-R['q'])**2)**2))[m].min(),0,(R['h']/(1-R['q']))[20]))
