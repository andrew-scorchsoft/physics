"""Checks Bondi's 1964 limit (Proc. R. Soc. A 282, 303): density at least three times pressure, density nowhere rising outwards, gives GM/(Rc^2) < 0.319.
Matter: a core that follows p = e/3, then an envelope of the stiffest kind allowed: constant density (Bondi: no sound limit) or p = e - const (sound at light speed).
No stability condition is used. Plain Runge-Kutta in ln r with u = m/r, v = 4 pi r^2 p, w = 4 pi r^2 e. usage: bondi.py"""
import numpy as np
def rhs(y,k):
    u,v,w=y; g=(w+v)*(u+v)/(1-2*u); dv=2*v-g            # g = -4 pi r^2 dp/dln r
    dw={'core':3*dv,'flat':2*w,'causal':2*w-g}[k]; return np.array([w-u,dv,dw])
def step(y,h,k): a=rhs(y,k);b=rhs(y+h/2*a,k);c=rhs(y+h/2*b,k);d=rhs(y+h*c,k); return y+h/6*(a+2*b+2*c+d)
def env(y,k,h):
    while True:
        z=step(y,h,k)
        if z[1]<=0:
            f=y[1]/(y[1]-z[1])
            for _ in range(8): q=step(y,h*f,k); f+=q[1]/((-rhs(q,k)[1])*h)
            return step(y,h*f,k)[0]
        y=z
for h in(.01,.005):
    r=1e-3; y=np.array([r*r/3,r*r/3,r*r]); best={'flat':(0,0),'causal':(0,0)}; s=0
    while s<14:
        if s>5:
            for k in best: best[k]=max(best[k],(env(y,k,h),y[2]/y[0]))
        y=step(y,h,'core'); s+=h
    print('step',h,{k:round(float(b[0]),6) for k,b in best.items()},' limit of an endless p=e/3 core, then envelope:',{k:round(float(env(np.array([3/14,1/14,3/14]),k,h)),6) for k in best})
