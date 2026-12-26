import numpy as np, sympy as sp
from scipy.integrate import solve_ivp
# LAWE sign: (r^4 GP e')' + r^3 e ((3G-4)P)' = 0, DP=-GP(3e+r e')
r=sp.symbols('r');e,H,P=[sp.Function(k)(r) for k in 'eHP']
L=sp.diff(r**4*H*e.diff(r),r)+r**3*e*sp.diff(3*H-4*P,r); DP=-H*(3*e+r*e.diff(r))
print('DP\'=-4eP\':',sp.simplify(L-r**3*(-DP.diff(r)-4*e*P.diff(r))),' DP\'=+4eP\':',sp.simplify(L-r**3*(-DP.diff(r)+4*e*P.diff(r))))
# clouds in r: softness k(x)=dmu/dx, variables lnv, lnu, angle. Compare radius where n=0 with first R where Hessian of E+P_ext V goes indefinite
def neg(R,sol,k,N=6000,x0=None):
    x=np.linspace(x0,R,N+1); xm=(x[1:]+x[:-1])/2; h=x[1]-x[0]
    def at(z): y=sol(z); v=np.exp(y[0]);u=np.exp(y[1]);return v,u,v*np.exp(z)
    vm_,um,mm=at(xm); v,u,m=at(x)
    # dV=y ; W=int m u[(y'/r^3)^2/k-4v(y/r^3)^2]dx, y(x0)=0, y(R) free. scale y=r^1.5 z
    r3m=np.exp(3*xm); r3=np.exp(3*x); km=np.array([k(z) for z in xm])
    A=mm*um/r3m**2/km/h; B=4*m*u*v/r3**2*h; B[-1]*=.5
    D=np.append(A[1:],0)+A-B[1:]; O=-A[1:]
    s=1/np.sqrt(np.abs(A)); 
    # Sturm count negative pivots
    c=0;d=D[0];c+=d<0
    for i in range(1,N): d=D[i]-O[i-1]**2/d; c+=d<0
    return c
def case(name,k,u0gap,x0=-7.,brk=()):
    f=lambda x,y:[np.exp(y[1])-1,3-np.exp(y[1])-k(x)*np.exp(y[0]),-(np.sin(y[2])**2+(1+2*np.exp(y[1]))*np.sin(y[2])*np.cos(y[2])+4*np.exp(y[1])*np.cos(y[2])**2)]
    ev=lambda x,y:y[2]+np.pi; ev.terminal=False
    s=solve_ivp(f,[x0,6],[2*x0,np.log(3-u0gap),-np.arctan(3)],events=ev,rtol=1e-10,atol=1e-12,dense_output=True,max_step=.01)
    if len(s.t_events[0])==0: print(name,'n never 0, vmax',np.exp(s.y[0]).max()); return
    X=s.t_events[0][0]; V=np.exp(s.sol(X)[0])
    lo,hi=X-1.5,min(X+1.5,6)
    print(name,'neg count at R=X-.02,X+.02:',neg(X-.02,s.sol,k,x0=x0),neg(X+.02,s.sol,k,x0=x0),' v at n=0: %.5f'%V,' max v up to there %.5f'%np.exp(s.sol(np.linspace(x0,X,4000))[0]).max())
g=lambda x,c,w,h:h*np.exp(-((x-c)/w)**2/2)/w/np.sqrt(2*np.pi)
case('isothermal',lambda x:1.,.6*np.exp(-14))
case('k=3',lambda x:3.,1.8*np.exp(-14))
for c in(-.5,0,.5,1): case('step at %g'%c,lambda x:1+g(x,c,.03,.8),.6*np.exp(-14))
case('dip',lambda x:1+g(x,.4,.03,1.5),.6*np.exp(-14))
for a in(.3,.5): case('softness ~ r^(%g-2)'%a,lambda x:1+.3*np.exp((a-2)*x),.3*3/(3+a)*np.exp(-7*a),x0=-7.)
