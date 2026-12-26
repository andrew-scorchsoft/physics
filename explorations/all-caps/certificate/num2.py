import numpy as np
from scipy.integrate import solve_ivp
def alg(r2,u,s,f):
    V,Y,Xi,C=u[:4]; th=s*f
    Z=1-f+f*Y; E=1/(1-2*th*r2*V); q=np.sqrt(1/E); w1=Z+th*Y; G=f*r2*(V+th*Y)*E; g=s*G; wE=th*r2*w1*E
    nu=(V+th*Y)/q; n=th*r2*nu; a=q+n; U=Z-V
    D=Xi-G; N1=2*th*Y/(nu*q)+n/q-2*a/q; NK=D*N1+a*Xi*w1*E/nu
    A=1+2*th**2*r2*Y; F=A*NK**2+(1-2*n**2)*NK*D+2*D**2
    Ra=(-2*a*a*NK**2-4*n**2*NK*D+4*D**2)/a-n*F/a**2+2*n*NK**2
    om=1-th*r2*C
    return th,Z,E,q,w1,G,g,wE,nu,n,a,U,D,N1,NK,A,F,Ra,om
def rhs(x,u,s,f):
    V,Y,Xi,C,et=u; r2=np.exp(2*x)
    th,Z,E,q,w1,G,g,wE,nu,n,a,U,D,N1,NK,A,F,Ra,om=alg(r2,u,s,f)
    dV=Z-3*V; dY=-r2*w1*(V+th*Y)*E
    dX=-s*G*G-(4*f*r2*V+2*f*th*r2*Y)*E+Xi*(3-g-wE)+Xi*(G-Xi)
    dC=-(2+Xi)*C+(V+Z+2*th*Y)*E*om
    lam=2*(3-g-wE-Xi)+2*A/(a*q)*(N1+a*w1*E/nu)+(1-2*n*n)/(a*q)-1-D
    dH=lam*et+(nu*Ra*om/(q*U)+f*r2*nu**2*F*C/(a*U*U))/q
    return [dV,dY,dX,dC,dH]
def star(s,f,x0=-7,n=2000,tol=1e-11):
    # centre: D=3,NK=3,nu=1/3+theta,U=2/3 -> eta0=9+27 theta
    e1=lambda x,u:u[1]; e1.terminal=True
    e2=lambda x,u:u[2]; e2.terminal=True
    S=solve_ivp(lambda x,u:rhs(x,u,s,f),(x0,30),[1/3,1,3,(4/3+2*s*f)/5,9.+27*s*f],method='DOP853',rtol=tol,atol=1e-13,events=[e1,e2],dense_output=True,max_step=.1)
    xs=np.linspace(x0,S.t[-1],n); u=S.sol(xs); r2=np.exp(2*xs)
    return xs,u,r2,alg(r2,u,s,f),('X' if len(S.t_events[1]) else 'y')
if __name__=='__main__':
    for s in [0,.01,.1,.333,.6,1]:
        for f in [0,.05,.2,.4,.6,.75,.85,.95,1]:
            xs,u,r2,al,en=star(s,f); th,Z,E,q,w1,G,g,wE,nu,n,a,U,D,N1,NK,A,F,Ra,om=al
            P=2*u[1]-r2*nu**2; h=u[4]/(D**2+NK**2); p=P<0; ph=P<=.1
            print(s,f,en,'eta/no min all %.3f  P<0 %.3f | *U min %.4f | eta %.3g %.3g'%(h.min(),h[p].min() if p.any() else 9,(h*U).min(),u[4].min(),u[4].max()), 'D2+N2 min %.3f'%(D**2+NK**2).min())
