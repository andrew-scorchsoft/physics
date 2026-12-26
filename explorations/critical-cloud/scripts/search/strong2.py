import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline
from slow import Uf
# iso curve as function of v
v0=1e-3
r=solve_ivp(lambda v,u:u*(3-v-u)/(v*(u-1)),[v0,2.434503067878],[Uf(v0)],rtol=1e-12,atol=1e-13,dense_output=True)
Uo=lambda v:np.where(v<v0,Uf(np.minimum(v,v0)),r.sol(np.maximum(v,v0))[0])
def parts(v):
    U=Uo(v);Uv=U*(3-v-U)/(v*(U-1));B=U*(2*U-v)/(U-1)
    N=B*(6-U)-4*U*v-B*B/U; return U,Uv,B,N/(v*(U-1))
def cp(v,c,eps=0.):
    U,Uv,B,Bv=parts(v); NB=6-U-2*B/U; Nu=-B-4*v+B*B/U**2
    return (v*(Bv+c*Uv)+c*(2*U-3+v)+c*NB-Nu+eps)/(v*(U-1))
for eps in (0,.02,.1):
    s=solve_ivp(lambda v,c:cp(v,c,eps*v),[2.434503067878,1e-3],[0.],rtol=1e-10,atol=1e-12,dense_output=True)
    vv=np.r_[1e-3,.01,.03,.1,.2,.4,.7,1,1.3,1.6,1.9,2.1,2.3,2.4]
    print('eps',eps,'c(v)',[round(float(s.sol(a)[0]),4) for a in vv])
    g=np.linspace(1e-3,2.4345,3000);U,Uv,B,Bv=parts(g);c=s.sol(g)[0];cv=cp(g,c,eps*g)
    worst=(9,)
    for fr in np.r_[1e-3,.003,.01,np.linspace(.02,.9999,120)]:
        w=U*fr;u=U-w;b=B+c*w
        I=(Bv+cv*w+c*Uv)*g*(u-1)-c*u*(3-g-u)-(b*(6-u)-4*u*g-b*b/u)
        q=I/(g*w); i=q.argmin(); worst=min(worst,(q[i],fr,g[i]))
    print('   min I/(v w)',worst,' min c',c.min())
