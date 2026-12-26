# strictly stable family (eps>0): u=(1-eps)b^2/(1+b), C=C0/(1+b), q=(e^b/(1+b))^(1-eps). Landscape of all static solutions at same b_h,Q
import numpy as np, sys
from scipy.integrate import solve_ivp,quad
from scipy.interpolate import CubicSpline
n,d=2,3
class Th:
    def __init__(s,z,ep):
        s.z,s.ep=z,ep; a=1-ep; s.s=np.sqrt(a)
        g=lambda b:b*b*np.exp(-a*b)*(1+b)**(-ep)
        bs=np.linspace(0,z*1.0+0,400)
        s.Itot=quad(g,0,z,epsabs=1e-14,epsrel=1e-13)[0]; s.C0=1/s.Itot
        # high-accuracy I(b) via ODE dense on [0,40]
        xs,ws=np.polynomial.legendre.leggauss(24); s.xs=(xs+1)/2; s.ws=ws/2; s.g=g
    def I(s,b): return sum(w*b*s.g(b*x) for x,w in zip(s.xs,s.ws))
    def b(s,p): return (1+p/(4*s.s))**2-1
    def U(s,p):
        b=s.b(p); a=1-s.ep; q=(np.exp(b)/(1+b))**a; u=a*b*b/(1+b); f=1-s.C0*s.I(b)
        return -2*(q*b**3*s.C0/(1+b)+(3-u)*q*q*f)-s.C0*b**4*s.K(p)/2
    def K(s,p): b=s.b(p); return (np.exp(b)/(1+b))**(1-s.ep)/(1+b)**2
    def W(s,al): return -al**3/(24*s.s)
def D(F,p,h=2e-4): return (F(p-2*h)-8*F(p-h)+8*F(p+h)-F(p+2*h))/(12*h)
def shoot(ph,T,t0,barrier=None):
    z=T.z;Q2=T.C0
    X=lambda p,b:T.U(p)+Q2*b**4*T.K(p)/2
    Xp=lambda p,b:D(T.U,p)+Q2*b**4*D(T.K,p)/2
    Xh=X(ph,z)
    if Xh>=0: return 'X_h>=0'
    p1=n*Xp(ph,z)/Xh; th=np.log(z); e=1e-5; rt=Xh*z**-3/n
    def rhs(t,y):
        p,pi,r,l=y; b=np.exp(t); pt=pi/r
        return [pt,Xp(p,b)*b**-3*np.exp(-l),X(p,b)*b**-3*np.exp(-l)/n,pt*pt/(2*n)]
    y0=[ph-e*p1,-e*rt*p1,-e*rt,-e*p1**2/(2*n)]
    E1=lambda t,y:y[2]-1e-9
    E2=lambda t,y:abs(y[0])-40
    E3=lambda t,y:y[0]+3.95*T.s
    for ev in(E1,E2,E3): ev.terminal=True
    s=solve_ivp(rhs,[th-e,t0],y0,rtol=1e-11,atol=1e-13,method='DOP853',events=[E1,E2,E3])
    if s.status!=0:
        w=[len(x)>0 for x in s.t_events]; return ['r=0','big','phi<min'][w.index(True)] if True in w else 'fail'
    p,pi,r,l=s.y[:,-1]; b=np.exp(t0); pt=pi/r; be=(pt-p)/b**2; al=p/b-be*b
    return al,be,3*(b**-3+p*p/(4*b**3)-r*np.exp(l))+1.5*T.W(p/b),s
if __name__=='__main__':
    ep=float(sys.argv[1])
    for z in map(float,sys.argv[2:]):
        T=Th(z,ep); ph0=4*T.s*(np.sqrt(1+z)-1); t0=np.log(1e-3)
        dl=T.g(z)*z*T.C0
        o0=shoot(ph0,T,t0)
        print('ep',ep,'z',z,'vB2 %.5f'%(dl/4),'RN %.5f'%(3/(4+z)),'C0 %.5f'%T.C0,'bald %.4f'%(3*z**-3+3*T.C0*z/4),'check',o0[:3])
        for ph in list(np.linspace(-3.5*T.s,ph0*2,34)):
            o=shoot(ph,T,t0)
            if type(o)is str: print('  %.4f'%ph,o)
            else: print('  phih %.4f%s al %.4f be-W\' %.5f  E-E0 %.6f'%(ph,'>' if ph>ph0 else '<',o[0],o[1]+o[0]**2/(8*T.s),o[2]-o0[2]))
