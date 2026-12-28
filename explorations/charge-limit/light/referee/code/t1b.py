from sol import *
t=time.time();g=mk(24,24);p=Prob(g,2);u=ads(g);R=g.resid(u,2.,0.);print('AdS resid',np.abs(R).max())
u,q,a,ok=p.newton(u,2.,0.001,tol=1e-11,ltol=1e-6)
# exact linear A_t: harmonic extension of a(1+r^2)^-4 : use integral on axis
from scipy.integrate import quad
Y=g.Y.x.astype(float);A=(u[5].reshape(g.nx,g.ny)[0]).astype(float)/0.001
for j in(4,10,16,20):
    R_=Y[j]*np.sqrt(2-Y[j]**2)/(1-Y[j]**2);ex=quad(lambda r:(1+r*r)**-4*r*R_/(r*r+R_*R_)**1.5,0,np.inf,epsabs=1e-13,epsrel=1e-12)[0];print(Y[j],A[j],ex,A[j]-ex)
print(time.time()-t)
