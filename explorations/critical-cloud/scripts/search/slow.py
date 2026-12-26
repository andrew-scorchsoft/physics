import numpy as np, mpmath as mp
from scipy.integrate import solve_ivp
# iso flow with zero mode, perturbation speed = s. state L=ln v, u, B=uX (k-free). slow drop: u->u*r, B fixed
def flow(x,s,): v=np.exp(s[0]);u,B=s[1],s[2]; return [u-1,u*(3-v-u),B*(6-u)-4*u*v-B*B/u]
def ser(v):   # series start on the iso curve, exact mode B=u(2u-v)/(u-1)
    # U(v)=3+a1 v+a2 v^2+..: solve v(U-1)U'=U(3-v-U)
    a=[3.0]
    import sympy as sp
    return a
import sympy as sp
V=sp.symbols('V'); cs=sp.symbols('c1:9'); Us=3+sum(c*V**(i+1) for i,c in enumerate(cs))
eq=sp.expand(V*(Us-1)*sp.diff(Us,V)-Us*(3-V-Us)); sol={}
for i,c in enumerate(cs):
    e=eq.coeff(V,i+1).subs(sol); sol[c]=sp.solve(e,c)[0]
Uf=sp.lambdify(V,Us.subs(sol))
def final(v1,delta,fast=False):
    u=Uf(v1);B=u*(2*u-v1)/(u-1)
    u2=u*np.exp(-delta)
    if fast: Y=u*(B/u)/(v1-B/u); X=v1*Y/(u2+Y); B=u2*X
    ev=lambda x,s:s[2]; ev.terminal=True; ev.direction=-1
    r=solve_ivp(flow,[0,60],[np.log(v1),u2,B],events=ev,rtol=1e-13,atol=1e-15,method='DOP853')
    return np.exp(r.y[0,-1])
base=final(1e-3,0); print('base %.12f'%base)
if __name__=='__main__':
  print('change in the largest stable GM/(R s^2): rows v at the drop, columns size of the drop in ln(density)')
  D=[.01,.05,.1,.2,.4,.8,1.5,3]
  print('v1      ',D)
  for v1 in (1e-3,3e-3,.01,.02,.04,.06,.1,.15,.2):
    print('slow %.3f'%v1,' '.join('%+.2e'%(final(v1,d)-final(v1,0)) for d in D))
  for v1 in (1e-3,.01,.1): print('fast %.3f'%v1,' '.join('%+.2e'%(final(v1,d,True)-final(v1,0)) for d in D))
