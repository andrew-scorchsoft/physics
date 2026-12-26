import numpy as np
from numpy import sqrt,sin,cos,arctan,pi,exp
def f(rs,U,s,th):
    V,Y,t,Om,c=U; Zs=1-th+Y;q=sqrt(1-2*s*rs*V);nn=(V+s*Y)/q;n=s*rs*nn;a=q+n
    Pn=s*(2*Y-rs*nn**2)/nn;zvn=(Zs-V)/nn;Nn=Pn+zvn;k0n=rs*nn;y=s*s*rs*Y
    S,C=sin(t),cos(t);r=(1+2*y)*S*S+(1-2*n*n)*S*C+2*C*C
    rn=(4*C*C-4*n*n*S*C-2*a*a*S*S)/r; ra=(n/a)*((a*a+n*n)*S*S-(1-2*n*n)*S*C-2*C*C)/r
    zz=(2*Zs-rs*nn*(Zs+s*Y)/q)/(Zs-V);h=1-c*Pn
    dt=r/a-Nn*sin(2*t)
    dO=rs*nn*(nn*q+Zs+s*Y)/(Zs-V)+Om*(3*q-k0n-2*a+4*n+Nn-2*q*zz)-Pn*Om**2
    dc=h*(rn+ra+Om)-c*(2*a-4*n-Nn+zvn*rn)
    d=np.array([Zs-3*V,-rs*nn*(Zs+s*Y)/q,dt/q,dO/q,dc/q])
    K0=2*s*Y/(nn*q)+(n-2*a)/q
    return d,(h,c,Pn,pi+arctan(K0)-t,(Zs-V)/V,r)
# jacobian at centre
for s,th in [(1,.5),(.3,.9)]:
    U0=np.array([1/3,th,pi/4,0,.5]);J=np.zeros((5,5))
    for i in range(5):
        e=np.zeros(5);e[i]=1e-6;J[:,i]=(f(0,U0+e,s,th)[0]-f(0,U0-e,s,th)[0])/2e-6
    print('f(U0)',f(0,U0,s,th)[0],'eig',np.sort(np.linalg.eigvals(J).real))
for s in [1e-4,.1,1/3,.6,1]:
    mh=9;mc=9;mcp=9;mz=9;ends=[]
    for th in np.concatenate([np.linspace(.004,.999,60),[.9999]]):
        U=np.array([1/3,th,pi/4,0,.5]);x=.5*np.log(1e-7);dx=.01;first=True
        while True:
            rs=exp(2*x); g=lambda u,X:f(exp(2*X),u,s,th)[0]
            o=f(rs,U,s,th)[1]
            if U[1]<=0 or o[3]<=0: ends.append((th,'Y' if U[1]<=0 else 'A'));break
            mh=min(mh,o[0]);mc=min(mc,o[1]);mz=min(mz,o[4])
            if o[2]<=0:mcp=min(mcp,o[1])
            k1=g(U,x);k2=g(U+dx/2*k1,x+dx/2);k3=g(U+dx/2*k2,x+dx/2);k4=g(U+dx*k3,x+dx)
            U=U+dx/6*(k1+2*k2+2*k3+k4);x+=dx*1.0
            if False:pass
    sw=''.join(e[1] for e in ends);print(s,'h',mh,1/(1+3*s),'c',mc,'cP<0',mcp,'z',mz,'ends switches',sum(sw[i]!=sw[i+1] for i in range(len(sw)-1)),flush=True)
