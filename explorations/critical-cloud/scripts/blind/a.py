# x=Gm/rs^2, y=4piGr^2rho/s^2, Pi=q*y ; d/dln r
from mpmath import mp,mpf,odefun,findroot
import mpmath as m
mp.dps=30
def rhs(u,s):
    x,y,L=s; K=x
    return [y-x,y*(2-K),-K*L*L/y+6*L-4*y-y*L/x]
# start: rho=1 - series isothermal: psi=xi^2/6-xi^4/120+xi^6/1890
e=mpf('1e-3')
psi=lambda t:t**2/6-t**4/120+t**6/1890; dps=lambda t:t/3-t**3/30+t**5/315
x0=e*dps(e); y0=e*e*m.exp(-psi(e)); Z=(2-x0)/(2*y0-x0**2); L0=1/(1/y0-Z)
print(L0)
from scipy.integrate import solve_ivp
import numpy as np
f=lambda u,s:[float(v) for v in rhs(u,s)]
def ev(u,s): return s[2]
ev.terminal=True
r=solve_ivp(f,[np.log(1e-3),6],[float(x0),float(y0),float(L0)],method='DOP853',rtol=1e-13,atol=1e-16,events=ev)
s=r.y[:,-1];print('marginal xi,x,y,x^2/2',np.exp(r.t[-1]),s,s[0]**2/2,'contrast',np.exp(2*r.t[-1])/s[1])
def e2(u,s): return s[0]-s[1]
e2.terminal=True
r=solve_ivp(lambda u,s:[s[1]-s[0],s[1]*(2-s[0])],[np.log(1e-3),6],[float(x0),float(y0)],method='DOP853',rtol=1e-13,atol=1e-16,events=e2)
s=r.y[:,-1];print('xmax',np.exp(r.t[-1]),s,'contrast',np.exp(2*r.t[-1])/s[1])
# mp check
g=odefun(lambda u,s:[s[1]-s[0],s[1]*(2-s[0])],m.log(e),[x0,y0],tol=mpf('1e-18'))
u1=findroot(lambda u:g(u)[1]-g(u)[0]**2/2,(1.8,1.9),solver='secant',tol=1e-15);print(m.exp(u1),g(u1))
u2=findroot(lambda u:g(u)[1]-g(u)[0],(2.2,2.3),solver='secant',tol=1e-15);print(m.exp(u2),g(u2))
import sympy as sp
x,y,K=sp.symbols('x y K')
Z=(2-x)/(2*y-x**2); F=lambda z:2*z-4*y*z**2-(1-y*z)/x
print(sp.simplify(sp.diff(Z,x)*(y-x)+sp.diff(Z,y)*y*(2-x)-F(Z)))
z=sp.symbols('z');print(sp.factor(sp.diff(F(z)/(y-x),y)))
