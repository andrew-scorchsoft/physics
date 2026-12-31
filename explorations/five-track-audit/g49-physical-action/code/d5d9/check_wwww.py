"""Exact <w wbar w wbar> vs 6D (1,0) tree amplitude; extract alpha1, alpha3 (units g5^2=1, a'=1)."""
from mpmath import *
mp.dps=20
F=lambda x: hyp2f1(.5,.5,1,x)
def I_tau(s,t,K=lambda tau:1):
    # x=lambda(i tau), dx/(x(1-x)F^2) = -pi dtau
    def f(tau):
        if tau>=1:
            q=exp(-pi*tau); lam=(jtheta(2,0,q)/jtheta(3,0,q))**4; l1=(jtheta(4,0,q)/jtheta(3,0,q))**4
        else:
            q=exp(-pi/tau); l1=(jtheta(2,0,q)/jtheta(3,0,q))**4; lam=(jtheta(4,0,q)/jtheta(3,0,q))**4
        return lam**(-s)*l1**(-t)*K(tau)
    L=1/(pi*abs(s))
    return pi*quad(f,[0,abs(t)/10,abs(t),.1,.5,1,3,10,L,5*L,15*L,40*L])
def I_x(s,t):
    # direct quadrature, 2F1 form; x=e^-v near 0, 1-x=e^-v near 1
    f=lambda x: x**(-s)*(1-x)**(-t)*F(x)**-2
    a=quad(lambda v: f(exp(-v))/(1-exp(-v)),[log(2),2,10,1/abs(s),5/abs(s),15/abs(s),45/abs(s)])
    g=lambda v: exp(t*v)*(1-exp(-v))**(-s-1)*(ln(16)/pi+v/pi if v>35 else F(1-exp(-v)))**-2
    b=quad(g,[log(2),2,10,35,100,1e3,1/abs(t),5/abs(t),15/abs(t),45/abs(t)] if abs(t)<5e-4 else [log(2),2,10,35,5/abs(t)+40,45/abs(t)+80])
    return a+b
def solve(s,t,I,r=0):
    u=-s-t
    P=I*t-(u-t)/(2*s); Qq=I*s-r*(u-s)/(2*t)       # contact parts of d12d34, d14d23
    # P=2a1-4a3 ; Qq=-4a1+2a3
    a3=-(2*P+Qq)/6; a1=(a3*2-Qq)/4
    return a1,a3
if __name__=="__main__":
    print("noncompact D9: quadrature x vs tau, then I*s+1, (I+1/s) vs 4ln2, alpha1, alpha3")
    for e in (.3,.1,.03,.01,.003,.001):
        s,t=mpf(-1.0)*e,mpf(-.7)*e
        I=I_tau(s,t); J=I_x(s,t)
        print(e,nstr(I,10),nstr(J,10),nstr(I+1/s,7),*[nstr(v,8) for v in solve(s,t,I)])
    print("4ln2=",nstr(4*log(2),8))
    s,t=mpf(-.7e-3),mpf(-1e-3)
    print("other angle",[nstr(v,8) for v in solve(s,t,I_tau(s,t))])
    # t=0 (N=1 D3 kinematics, null complex separations)
    s=mpf(-1e-3); q=lambda tau:0
    print("t=0:", nstr(solve(s,mpf(-1e-30),I_tau(s,mpf(-1e-12)))[1],8), nstr(s*I_tau(s,mpf(-1e-12)),8))
    # compact: square torus, h_w = rho*n^2 each direction, rho=L^2/(4pi^2 a') ; r=(2pi)^4 a'^2/V4 = rho^-2
    print("compact: rho, r, alpha1, alpha3, r/4  (momenta << 1/L^2)")
    for rho in (mpf(1),mpf(2),mpf(1)/2,mpf(4)):
        r=rho**-2
        th=lambda A: jtheta(3,0,exp(-pi*A)) if A>=1 else jtheta(3,0,exp(-pi/A))/sqrt(A)
        K=lambda tau: th(rho*tau)**4
        for e in (1e-2,1e-3):
            s,t=-mpf(e),-mpf(.7)*e
            # split off the tau->0 pole r/tau^2: integrate in sigma=1/tau
            def f(tau):
                if tau>=1: q=exp(-pi*tau); lam=(jtheta(2,0,q)/jtheta(3,0,q))**4; l1=(jtheta(4,0,q)/jtheta(3,0,q))**4
                else: q=exp(-pi/tau); l1=(jtheta(2,0,q)/jtheta(3,0,q))**4; lam=(jtheta(4,0,q)/jtheta(3,0,q))**4
                return lam**(-s)*l1**(-t)*K(tau)
            pts=lambda a:[1,3,10,1/(pi*a),5/(pi*a),15/(pi*a),45/(pi*a)]
            I=pi*quad(f,pts(abs(s)))+pi*quad(lambda y:f(1/y)/y**2,pts(abs(t)))
            print(nstr(rho,3),nstr(r,5),e,*[nstr(v,7) for v in solve(s,t,I,r)],nstr(r/4,7))
    # forward residues (unitarity): coefficients of F^-2/(1-x)
    c=taylor(lambda x:F(x)**-2/(1-x),0,14); print("forward residues",[nstr(v,5) for v in c])
