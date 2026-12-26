# PROOF.md section 6 system (V,Y,t,Om,c) integrated on its own, against c = a q U eta/(omega nu F), h = 1-cP/n, tan t = N_K/D from the certified variables
import numpy as np
from scipy.integrate import solve_ivp
from num2 import star
def F6(x,u,s,th):
    V,Y,t,Om,c=u; p=np.exp(2*x); Z=1-th+Y; q=np.sqrt(1-2*s*p*V); nn=(V+s*Y)/q; n=s*p*nn; a=q+n; Pn=s*(2*Y-p*nn**2)/nn; un=(Z-V)/nn; Nn=Pn+un
    S,C=np.sin(t),np.cos(t); y=s*s*p*Y; r=(1+2*y)*S*S+(1-2*n*n)*S*C+2*C*C
    rn=(4*C*C-4*n*n*S*C-2*a*a*S*S)/r; ra=n/a*((a*a+n*n)*S*S-(1-2*n*n)*S*C-2*C*C)/r; h=1-c*Pn
    dt=r/a-Nn*np.sin(2*t); zz=(2*Z-p*nn*(Z+s*Y)/q)/(Z-V)
    dO=p*nn*(nn*q+Z+s*Y)/(Z-V)+Om*(3*q-p*nn-2*a+4*n+Nn-2*q*zz)-Pn*Om**2
    dc=h*(rn+ra+Om)-c*(2*a-4*n-Nn+un*rn)
    return [Z-3*V,-p*nn*(Z+s*Y)/q,dt/q,dO/q,dc/q]
for s in (.001,.1,.5,1):
    for f in (.05,.5,.8,.99):
        xs,u,r2,al,en=star(s,f,x0=-8); X=xs+.5*np.log(f)
        S=solve_ivp(lambda x,u:F6(x,u,s,f),(X[0],X[-1]),[1/3,f,np.pi/4,0,.5],method='DOP853',rtol=1e-11,atol=1e-13,t_eval=X); V,Y,t,Om,c=S.y
        th,Z,E,q,w1,G,g,wE,nu,n,a,U,D,N1,NK,A,F,Ra,om=al; c2=a*q*U*u[4]/(om*nu*F); O2=n*q*(1-om)/(om*th*r2*U*s)
        t2=np.arctan2(NK,D); t2=np.where(t2<0,t2+2*np.pi,t2); k=xs>-3
        K0=2*s*Y/(nu*q)*1+(n-2*a)/q; endgap=min(Y[-1],np.pi+np.arctan(K0[-1])-t[-1]); Pn=s*(2*Y-f*r2*nu**2)/nu; h=1-c*Pn
        print('s=%.3f th=%.2f max|c-c2| %.1e |Om| %.1e |t| %.1e  end %s: min(Y,T0-t) %.1e  min c %.4f min h %.4f 1/(1+3s th) %.4f'%(s,f,abs(c-c2)[k].max(),abs(Om-O2)[k].max(),abs(t-t2)[k].max(),en,endgap,c.min(),h.min(),1/(1+3*s*f)))
