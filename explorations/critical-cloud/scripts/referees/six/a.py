# (A) check splitting (9)->I/w ; (B) S_b & D sign near centre and globally, independent code
import numpy as np, sympy as sp
from scipy.integrate import solve_ivp
from scipy.optimize import fsolve
v,U,w,c,cp,B0=sp.symbols('v U w c cp B0')
Up=U*(3-v-U)/(v*(U-1))
B0e=U*(2*U-v)/(U-1)
B0p=sp.diff(B0e,v)+sp.diff(B0e,U)*Up
u=U-w; beta=B0e+c*w
N=beta*(6-u)-4*u*v-beta**2/u
# beta_v at fixed u: B0'+c'(U-u)+c U'
I=(B0p+cp*w+c*Up)*v*(u-1)-c*u*(3-v-u)-N
L0=-v*B0p-v*c*Up+v*cp*(U-1)-c*(3+v+U)-B0e-4*v+(B0e/U)**2+2*c*B0e/U
print('split',sp.simplify(I-w*(L0+w*((c+B0e/U)**2/(U-w)-v*cp))))
def lin(s,k,th,b0kp,X0=-7,Xe=2.0,dense=True):
    k0=1/s
    r0=np.exp(2*X0)
    def f(x,Y):
        V,y,z,b=Y; r=np.exp(2*x)   # scaled: v=r V etc
        vv,yy,zz=r*V,r*y,r*z; w=y+z; E=1/(1-2*vv); g=(vv+yy)*E; 
        G=g*g+(4*vv+2*yy)*E
        # b=r*bb
        return [z-3*V,-w*g,-k*w*g,-w*G+b*(3-2*g-r*w*E)-b0kp*b*b/w]
    ev=lambda x,Y:Y[1]; ev.terminal=True
    # series start: leading V=1/3; b bb=3 w/kp
    return solve_ivp(f,[X0,Xe],[1/3,th,1,3*(1+th)/b0kp],rtol=1e-12,atol=1e-15,dense_output=dense,events=ev,method='DOP853' if 0 else 'Radau')
def D(s,k,th,xs):
    S=lin(s,k,th,1/s); out=[]
    g=None
    for x in xs:
        if x>=S.t[-1]: break
        r=np.exp(2*x);V,y,z,b=S.sol(x)
        vv,yy=r*V,r*y
        def eq(p):
            L=lin(s,1/s,p[0],1/s,Xe=p[1]+.01)
            q=L.sol(p[1]);R=np.exp(2*p[1]);return [R*q[0]/vv-1,R*q[1]/yy-1]
        p=fsolve(eq,g if g is not None else [th,x],xtol=1e-12); g=p
        L=lin(s,1/s,p[0],1/s,Xe=p[1]+.01).sol(p[1]);R=np.exp(2*p[1])
        out.append((r,(r*b-R*L[3])/r**3,(R*L[2]-r*z)/r**2,p[0]))
    return out,np.exp(2*S.t[-1])
for k in (1.5,2,2.8,2.95,4,8,20):
    o,re=D(1.,k,.3,[-2.5,-2,-1.5,-1,-.6,-.3])
    d2=(k-1)*1.3*(1/3+.3)/5; pred=(32/15*d2-9*d2**2/1.3)/7
    print(k,'pred D/rho^3 %.4f  Delta2 %.4f'%(pred,d2),'surf rho %.3f'%re,[('%.4f %.4f %.4f th%.3f'%t) for t in o])
