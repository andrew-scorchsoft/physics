# explicit n=2 family: q=e^B/(1+B), C=C0/(1+B), phi=4(sqrt(1+b)-1), K=e^b/(1+b)^3, Q^2=C0. Static solutions of the SAME theory at same b_h,Q
import numpy as np, sys
from scipy.integrate import solve_ivp
from scipy.special import gammainc
n,d=2,3
G=lambda b:2*gammainc(3,b)
def theory(z):
    C0=1/G(z)
    def U(p):
        b=(1+p/4)**2-1
        q=np.exp(b)/(1+b); u=b*b/(1+b); f=1-C0*np.where(abs(b)>1e-3,I(b),b**3/3-b**4/4+b**5/10)
        return -2*(b**3*C0*np.exp(b)/(1+b)**2+(3-u)*q*q*f)-C0*b**4*np.exp(b)/(1+b)**3/2
    def K(p):
        b=(1+p/4)**2-1; return np.exp(b)/(1+b)**3
    return C0,U,K
I=lambda b:2-np.exp(-b)*(b*b+2*b+2)
def D(F,p,h=1e-4): return (F(p-2*h)-8*F(p-h)+8*F(p+h)-F(p+2*h))/(12*h)
def shoot(ph,z,C0,U,K,Q2,t0=np.log(2e-3)):
    X=lambda p,b:U(p)+Q2*b**4*K(p)/2
    Xp=lambda p,b:D(U,p)+Q2*b**4*D(K,p)/2
    Xh=X(ph,z)
    if Xh>=0: return None
    p1=n*Xp(ph,z)/Xh; th=np.log(z); e=1e-5
    # series one step
    rt=Xh*z**-3/n
    def rhs(t,y):
        p,pi,r,l=y; b=np.exp(t); pt=pi/r
        return [pt,Xp(p,b)*b**-3*np.exp(-l),X(p,b)*b**-3*np.exp(-l)/n,pt*pt/(2*n)]
    y0=[ph-e*p1,-e*rt*p1,-e*rt,-e*p1**2/(2*n)]
    ev=lambda t,y:y[2]-1e-9; ev.terminal=True
    ev2=lambda t,y:abs(y[0])-30; ev2.terminal=True
    ev3=lambda t,y:y[0]+3.9; ev3.terminal=True
    s=solve_ivp(rhs,[th-e,t0],y0,rtol=1e-11,atol=1e-13,method='DOP853',events=[ev,ev2,ev3])
    if s.status!=0: return None
    p,pi,r,l=s.y[:,-1]; b=np.exp(t0); pt=pi/r
    # phi=a b+be b^2 + g b^3: use two pts
    be=(pt-p)/b**2; al=p/b-be*b
    rDP=r*np.exp(l)
    W=lambda a:-a**3/24
    E=3*(b**-3+p*p/(4*b**3)-rDP)+1.5*W(p/b)
    return al,be,E
if __name__=='__main__':
    for z in map(float,sys.argv[1:]):
        C0,U,K=theory(z); Q2=C0; ph0=4*(np.sqrt(1+z)-1)
        dl=z**3*np.exp(-z)/G(z)
        print('z=mu rho/Ts',z,'vB2',dl/4,'RN',3/(4+z),'line',.75-z/2,'phi_h',ph0,'C0',C0,'bald energy',3*z**-3+3*Q2*z/4)
        for ph in sorted(list(np.linspace(-3,ph0*1.6,24))+[ph0]):
            o=shoot(ph,z,C0,U,K,Q2)
            if o: print('  phih %.4f alpha %.5f beta %.5f  beta-W\' %.5f  E %.5f  E-C0 %.6f'%(ph,*o[:2],o[1]+o[0]**2/8,o[2],o[2]-C0))
            else: print('  phih %.4f none'%ph)
