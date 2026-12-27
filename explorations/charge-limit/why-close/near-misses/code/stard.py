# general boundary dimension d; units L=1, action R+..-F^2-4|DPhi|^2-4m^2|Phi|^2; weak gravity charge q_W=Delta/mu*, mu*^2=(d-1)/(2(d-2))
import numpy as np, sys
from scipy.integrate import solve_ivp
def rhs(r,y,q,mu2,d):
    m,h,A,E,P,Pp=y        # g=1+r^2-m/r^(d-2)
    g=1+r*r-m/r**(d-2); 
    if g<=0 or h<=0 or abs(P)>1e4: raise ValueError('horizon')
    sh=np.sqrt(h); a2=q*q*A*A*P*P/(g*h)
    rho=E*E/r**(2*d-2)+2*(a2+g*Pp**2+mu2*P*P)
    dm=2*r**(d-1)*rho/(d-1); dlh=2/(d-1)*r*(4*a2+4*g*Pp**2)/g
    gp=2*r-dm/r**(d-2)+(d-2)*m/r**(d-1)
    return [dm,h*dlh,E*sh/r**(d-1),2*q*q*r**(d-1)*A*P*P/(g*sh),Pp,((mu2-q*q*A*A/(g*h))*P-((d-1)*g/r+g*dlh/2+gp)*Pp)/g]
def sol(P0,a,x,D,d,R,tol=1e-12):
    q=x*D*np.sqrt(2*(d-2)/(d-1)); A0=a*D/q; mu2=D*(D-d); r0=1e-3
    c=(mu2-q*q*A0*A0)*P0/(2*d); rho0=2*(q*q*A0*A0+mu2)*P0*P0
    y0=[2*rho0*r0**d/(d-1)/d,1.,A0+q*q*A0*P0*P0*r0**2/d,2*q*q*A0*P0*P0*r0**d/d,P0+c*r0**2,2*c*r0]
    s=solve_ivp(rhs,(r0,R),y0,args=(q,mu2,d),method='DOP853',rtol=tol,atol=tol*1e-3)
    if not s.success or not np.isfinite(s.y[:,-1]).all(): raise ValueError('ode')
    return s,q
def F(P0,a,x,D,d,R):
    s,q=sol(P0,a,x,D,d,R); y=s.y[:,-1]; r=s.t[-1]
    return (D*y[4]+r*y[5])*r**(d-D)/P0
def G(v,D,d,R,e=3e-4):
    P,a,x=v; f=lambda p,b:F(p,b,x,D,d,R); f0=f(P,a)
    return np.array([f0,(f(P+e,a)-f(P-e,a))/(2*e),(f(P,a+e)-f(P,a-e))/(2*e)])
def newton(v,D,d,R,it=40):
    v=np.array(v,float)
    for k in range(it):
        g=G(v,D,d,R); J=np.zeros((3,3))
        for j in range(3):
            dv=np.zeros(3); dv[j]=1e-4; J[:,j]=(G(v+dv,D,d,R)-g)/1e-4
        st=-np.linalg.solve(J,g); cap=np.array([.03,.05,.005]); s=min(1,(cap/np.abs(st)).min()); v=v+s*st
        if s==1 and np.abs(st).max()<1e-7: return v,np.abs(g).max()
    raise ValueError('no conv %s'%v)
def run(v,Ds,d,R):
    pts=[]
    for D in Ds:
        if len(pts)>=2:
            (D1,v1),(D2,v2)=pts[-2:]; t=(1/D-1/D2)/(1/D2-1/D1); g=v2+t*(v2-v1)
        else: g=v
        try:
            v,res=newton(g,D,d,R); pts.append((D,v)); print('d%d D %.3f R%g Phi0 %.5f qA0/D %.5f q_c/q_W %.6f res %.1e'%(d,D,R,*v,res),flush=True)
        except Exception as ex: print(D,'fail',ex,flush=True); break
if __name__=="__main__":
    v=[float(t) for t in sys.argv[1:4]]; run(v,[float(t) for t in sys.argv[4].split(',')],int(sys.argv[5]),float(sys.argv[6]))
