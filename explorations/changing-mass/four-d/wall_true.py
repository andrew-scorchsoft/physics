"""True wave for a wall at rest: mu=1 for x<0, 2 for x>0, same blurred source and detectors (centred on the wall).
Transform across the wall plane (q), finite differences along x. usage: wall_true.py Tmax"""
import numpy as np, sys
from numpy.polynomial.legendre import leggauss
from scipy.special import j0
def go(Tmax,R=2.,S=1.,h=.05,nq=None,qmax=7.,wall=True):
    nq=nq or int(40+5*max(0,Tmax-8))
    L=Tmax+2*S+R+1; n=int(round(L/h)); X=(np.arange(-n,n)+.5)*h; dt=h/2
    mu=np.where(X<0,1.,2.) if wall else np.ones(len(X))
    x,w=leggauss(nq); q=(x+1)*qmax/2; w=w*qmax/2
    # transverse transform of b: int 2 pi p J0(q p) b dp
    pg,pw=leggauss(80); p=(pg+1)*R/2; pw=pw*R/2; nb=1/(4*np.pi*R**3*8/105)
    r2=p[:,None]**2+X[None]**2; b=nb*np.where(r2<R*R,(1-r2/R/R)**2,0)
    bq=np.array([(2*np.pi*p*pw*j0(qi*p))@b for qi in q])   # nq x nX
    wt=lambda t: np.where(abs(t)<S,15/16/S*(1-(t/S)**2)**2,0.)
    Td=np.arange(2*S,Tmax+1e-9,.25); out=np.zeros(len(Td))
    A=np.zeros_like(bq); Ap=A.copy(); steps=int(round((Tmax+2*S)/dt)); om=q[:,None]**2+mu[None]
    B=q*w/(2*np.pi)*h
    for i in range(steps):
        t=-S+i*dt
        lap=np.zeros_like(A); lap[:,1:-1]=(A[:,2:]-2*A[:,1:-1]+A[:,:-2])/h**2
        An=2*A-Ap+dt*dt*(lap-om*A+wt(t)*bq); Ap,A=A,An; tn=t+dt
        near=np.abs(Td-tn)<S
        if near.any(): out[near]+=wt(tn-Td[near])*dt*np.sum(B*np.sum(A*bq,1))
    return Td,out
if __name__=="__main__":
    T=float(sys.argv[1]); Td,o=go(T,wall=False); Td,g=go(T)
    print("# Td  true(wall)  true(no wall, mu=1, check)")
    for a,b,c in zip(Td,g,o): print("%6.2f %+.6f %+.6f"%(a,b,c))
