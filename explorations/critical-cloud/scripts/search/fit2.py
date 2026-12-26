import numpy as np
from strong2 import *
def run(E,d,p):
    ef=lambda v:.1*v+E*(v/2.4345)**p
    s=solve_ivp(lambda v,c:cp(v,c,ef(v)),[2.434503067878,1e-3],[0.],rtol=1e-10,atol=1e-13,dense_output=True)
    g=np.linspace(1e-3,2.4344,3000);U=Uo(g);H=(2*U-g)/s.sol(g)[0]
    if H.min()<=0 or H.max()>50: return None
    h=np.poly1d(np.round(np.polyfit(g,H,d,w=1/H**1.5),4)); c=(2*U-g)/h(g);Uv=U*(3-g-U)/(g*(U-1));cv=(2*Uv-1)/h(g)-(2*U-g)*h.deriv()(g)/h(g)**2
    B=U*(2*U-g)/(U-1);Bv=(B*(6-U)-4*U*g-B*B/U)/(g*(U-1)); m=9
    for fr in np.r_[1e-3,np.linspace(.01,.9999,120)]:
        w=U*fr;u=U-w;b=B+c*w; q=((Bv+cv*w+c*Uv)*g*(u-1)-c*u*(3-g-u)-(b*(6-u)-4*u*g-b*b/u))/(g*w)
        i=q.argmin(); 
        if q[i]<m:m=q[i];at=(round(g[i],3),fr)
    return m,at,c.min(),h.c[::-1].tolist()
for E in (.3,.6,1,1.5,2.5):
  for p in (4,8,16):
    for d in (3,4,5):
      r=run(E,d,p)
      if r and r[0]>0.02: print(E,p,d,r)
