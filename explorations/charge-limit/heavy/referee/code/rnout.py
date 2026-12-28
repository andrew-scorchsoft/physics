# exact round extremal RN-AdS outside: integrate the static scalar regular solution rho^{-1/2+nu} outward; count nodes and sign of growing part at infinity (>0 no node: hole is stable outside, throat condition decides)
import numpy as np
from scipy.integrate import solve_ivp
def nu2(D,q,r): k2=6+1/r**2; return .25+D*(D-3)/k2-q*q*(3+1/r**2)/k2**2
def qBF(D,r):
    k2=6+1/r**2; return np.sqrt((.25+D*(D-3)/k2)*k2**2/(3+1/r**2))
def test(D,q,rp):
    m2=D*(D-3); mu2=1+3*rp**2; n=np.sqrt(max(nu2(D,q,rp),0)); 
    # f=(r-rp)^2 (r^2+2rp r+3rp^2+1)/r^2 ; A=mu(1-rp/r). psi=phi*(x)^{1/2-nu}, x=r-rp; use t=ln x
    def rhs(t,y):
        x=np.exp(t); r=rp+x; g=(r*r+2*rp*r+3*rp**2+1)/r**2; f=x*x*g; gp=(2*r+2*rp)/r**2-2*g/r; fp=2*x*g+x*x*gp
        A2=mu2*(x/r)**2
        # phi'' + (f'/f+2/r)phi' = (m2/f - q2A2/f^2)phi ; in t: phi_tt + (x(f'/f+2/r)-1)phi_t = x^2(..)phi
        return [y[1], -(x*(fp/f+2/r)-1)*y[1]+x*x*(m2/f-q*q*A2/f**2)*y[0]]
    e=-1/2+n; s=solve_ivp(rhs,(-18,8),[1.,e],method='DOP853',rtol=1e-10,atol=1e-30,dense_output=True)
    y=s.y[0]; nodes=int(np.sum(np.diff(np.sign(y))!=0)); return nodes, s.y[1,-1]/s.y[0,-1]
for D in (8.,1.5+np.sqrt(102.25)):
    for r in (.3,.5,.7,.9,1.2,1.4344,2.1365,3.,5.,10.):
        q=qBF(D,r)*(1-1e-12); print('D=%.3f r=%.4f x_BF=%.5f nodes=%d  dlnphi/dlnr(inf)=%+.3f (D-3=%.3f means nodeless growing: stable outside)'%(D,r,q/D,*test(D,q,r),D-3))
