# Independent definition check: original variables, finite differences between neighbouring stars (fixed r, fixed eps0),
# versus the scaled eta, T, P used in prove.cpp (through num2.py).
import numpy as np
from scipy.integrate import solve_ivp
from num2 import star
def orig(s,pc,ec,xs):   # integrate v,y,z,X from small r, X from its own equation
    k=1/s; e0=ec-pc/s; r0=np.exp(xs[0]-6); q0=r0*r0
    def F(x,u):
        v,y,X=u; r2=np.exp(2*x); z=k*y+e0*r2; E=1/(1-2*v); w=y+z; g=(v+y)*E
        return [z-v,2*y-w*g,-g*g-(4*v+2*y)*E+X*(3-g-w*E)+k*X*(g-X)]
    S=solve_ivp(F,(np.log(r0),xs[-1]),[ec*q0/3,pc*q0,3*s],method='DOP853',rtol=2e-13,atol=1e-16,t_eval=xs)
    v,y,X=S.y; z=k*y+e0*np.exp(2*xs); q=np.sqrt(1-2*v); a=(1+y-v)/q; n=(v+y)/q; g=n/q; w=y+z
    J=X*w/(g-X); m=n*(a*a-1-2*a*n)/q-a*n*J/q**2; return v,y,z,X,q,a,n,g,m
bad=0
for s in (.02,.2,.5,1):
    for f in (.1,.4,.7,.9):
        t,u,r2h,al,en=star(s,f,x0=-7,n=50); th=s*f; i=slice(32,49); xs=t[i]+.5*np.log(th)
        h=2e-5*th; c=orig(s,th,1.,xs); p=orig(s,th+h,1+h/s,xs); mi=orig(s,th-h,1-h/s,xs); d=[(P-M)/(2*h) for P,M in zip(p,mi)]
        v,y,z,X,q,a,n,g,m=c; dv,dq,da,dm,dy=d[0],d[4],d[5],d[8],d[1]
        K=m/n**2; R=n*n/a*((1+2*y)*K*K+(1-2*n*n)*K+2); P=a*a-1-2*n*n
        Sx=(R*da-P*dm)/(1+K*K); Cx=(R*dq+(z-v)*dm)/(1+K*K)
        D=al[12][i]; NK=al[14][i]; et=u[4][i]; z0=np.exp(2*xs)*(1-f)
        C2=(z-v)*et*2*z0*dv*s/(D*D+NK*NK)
        okp=abs(K)<30
        e1=np.max(abs(Cx/C2-1)[okp]); e2=np.max(abs(X-(g+dy/dv))/s); e3=np.max(abs(X/s-u[2][i])); 
        print('s=%.2f phi=%.1f C direct/scaled-1 %.1e | X-(g+dy/dv) %.1e | Xi %.1e | S>0 %s C>0 %s dv>0 %s'%(s,f,e1,e2,e3,(Sx>0).all(),(Cx>0).all(),(dv>0).all()))
