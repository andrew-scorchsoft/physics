import numpy as np
from scipy.special import iv,j0
from scipy.integrate import quad
def M(tau,m2,D,rho=1.):
    # g^2 + (D^2/rho) g^2 * M with g = J0(m tau)/2
    c=D*D/(2*rho); sig=np.sqrt(2*m2*(np.sqrt(1+c*c/(4*m2*m2))-1))
    f=lambda th: (lambda nu,s: s*j0(np.sqrt(nu)*tau)/(s*s+c*c)*2*m2*np.cos(th))(2*m2*(1+np.sin(th)),2*m2*np.cos(th))
    I=quad(f,-np.pi/2,np.pi/2,limit=400)[0]
    return c/(4*np.sqrt(4*m2*m2+c*c))*iv(0,sig*tau)+I/(4*np.pi), sig
if __name__=="__main__":
    for D in(.5,1):
        for t in(6,10,20,30,40): print(D,t,"forced rms",np.sqrt(M(t,1.,D)[0]),"rate",M(t,1.,D)[1]/2, "chain rms",np.sqrt(0))
