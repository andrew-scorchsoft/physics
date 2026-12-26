# independent check: turning point of M(Pc) at fixed Pext for EOS with a jump, vs Pi=0; and FEM eigenvalue
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
def star(Pc,Pext,P0,lam,off,c2in,c2out):
    # rho = P/c2out for P<P0 ; rho = lam*P0/c2out + (P-P0)/c2in inside. (c2<=1)
    rho=lambda P,inn: (lam*P0/c2out+(P-P0)/c2in) if inn else P/c2out
    segs=[]; e=1e-3; inn=Pc>P0; r0=rho(Pc,inn); r=e/np.sqrt(r0)
    k=1/(c2in if inn else c2out)
    m=4*np.pi/3*r0*r**3; P=Pc-2*np.pi/3*r0*r0*r*r
    y=4*np.pi*r*r*rho(P,inn); x=m/r; Pi=9.0/k   # q k x=3,y=3x
    # integrate in ln r of (m,P,z) using h=1-1/q variables via Pi
    s=[m,P,Pi]; u=np.log(r)
    def rhs(u,s,inn):
        r=np.exp(u);m,P,L=s;R=rho(P,inn);x=m/r;y=4*np.pi*r*r*R;K=x/(c2in if inn else c2out)
        return [y*r,-R*m/r,-K*L*L/y+6*L-4*y-y*L/x]
    for inn in ([True,False] if inn else [False]):
        tgt=max(P0,Pext) if inn else Pext
        ev=lambda u,s,inn:s[1]-tgt
        ev.terminal=True
        o=solve_ivp(rhs,[u,u+30],s,args=(inn,),events=ev,rtol=1e-11,atol=1e-14,method='LSODA',dense_output=True)
        segs.append((o,inn)); u=o.t[-1]; s=list(o.y[:,-1])
        if inn and tgt==P0:
            r=np.exp(u);y1=4*np.pi*r*r*rho(P0,True);y2=4*np.pi*r*r*rho(P0,False)
            s[2]=1/(1/y2-1/y1+1/s[2])
        if s[2]<0: pass
    return s[0],np.exp(u),s[2],segs
rho=0
for lam,c2in,c2out,P0 in((1.2,1.,1.,5.),(1.4,1.,1.,3.),(1.6,.5,1.,4.),(1.3,.7,.9,8.)):
    Ps=np.exp(np.linspace(np.log(1.2),np.log(40),120)); M=[];Pi=[];X=[]
    for Pc in Ps:
        a=star(Pc,1.,P0,lam,0,c2in,c2out);M.append(a[0]);Pi.append(a[2]);X.append(a[0]/a[1])
    M=np.array(M);Pi=np.array(Pi);d=np.gradient(M,np.log(Ps));
    i=[j for j in range(1,len(Ps)) if (Pi[j]>0)!=(Pi[j-1]>0) and abs(Pi[j]-Pi[j-1])<5]
    j=[j for j in range(1,len(Ps)) if (d[j]>0)!=(d[j-1]>0)]
    print(lam,c2in,c2out,P0,'Pi sign change Pc',Ps[i],'dM/dPc sign change Pc',Ps[j],'x there',np.array(X)[i])
