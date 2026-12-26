import numpy as np
from scipy.integrate import solve_ivp,simpson
A=3.0;k=1.5
mu=lambda x:1+A*np.exp(-k*x)
def F(x,y):
    v,lu,q,n=y;u=np.exp(lu)
    return [v*(u-1),3-u-v*mu(x),u*q+n,-4*u*q-(1+u)*n]
x0=-30;v0=np.exp(2*x0)
ev=lambda x,y:y[3]; ev.terminal=True
s=solve_ivp(F,[x0,20],[v0,np.log(3),1,-3],rtol=1e-11,atol=1e-30,dense_output=True,events=ev,method='LSODA')
x2=s.t[-1];print('x2',x2,'v,u',s.y[0,-1],np.exp(s.y[1,-1]),'q',s.y[2,-1])
R=x2+.2
s2=solve_ivp(lambda x,y:[y[0]*(np.exp(y[1])-1),3-np.exp(y[1])-y[0]*mu(x)],[x2,R],s.y[:2,-1],rtol=1e-11,dense_output=True)
fx2=s.y[2,-1]/s.y[0,-1]
def W(e,cut=True):
    x=np.linspace(e,x2,200001);v,lu,q,n=s.sol(x);u=np.exp(lu);p=n/u;f=(q+p)/v
    # f from cancellation: safe for e>-12
    fe=f[0];T=fe*np.exp(3*(e-x)) if cut else 0
    a=simpson(v*np.exp(x)*u*(p**2*mu(x)-4*v*(f-T)**2),x=x)
    y=np.linspace(x2,R,20001);v,lu=s2.sol(y);u=np.exp(lu)
    g=fx2*np.exp(3*(x2-y))-(fe*np.exp(3*(e-y)) if cut else 0)
    return a-simpson(v*np.exp(y)*u*4*v*g**2,x=y),fe*np.exp(e)
for e in (-1,-2,-3,-4,-6,-8): print(e,'W cut %.6g xi(e) %.4g'%W(e),'W uncut %.6g'%W(e,False)[0])
y=np.linspace(x2,R,20001);v,lu=s2.sol(y)
print('exact W =',-simpson(v*np.exp(y)*np.exp(lu)*4*v*(fx2*np.exp(3*(x2-y)))**2,x=y))
for e in (-10,-12,-14): print(e,'W cut %.6g xi(e) %.4g'%W(e))
