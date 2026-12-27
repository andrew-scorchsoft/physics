"""Same attack through the forward problem (g27_nonlinear.bondi): incident news
I'(v)=sum c_j cos(j pi v/d); j>=1 only => zero endpoint value of the radiation field.
Compared with the linear constrained operator value rho_c(d)."""
import numpy as np, sys
from scipy.optimize import minimize
from g27_linear_norm import kernel_table,k2fun,norm
from g27_nonlinear import bondi
K2=k2fun(kernel_table(N=200,beta=10.,rtol=1e-9)); J=10
rng=np.random.default_rng(3)
def F(C,d,I0,j0,N,nt):
    j=np.arange(j0,j0+J); n=(C**2)@np.where(j==0,1.,.5); s=np.sqrt(2*I0/(n*d))
    I,M=bondi(lambda v:s*(C@np.cos(np.pi*j*v/d)),d,N=N,nt=nt); return M/I
for j0,zero in ((0,False),(1,True)):
    for d in (3.,10.,30.,60.):
        rho=norm(K2,d,8192,zero)**-2
        for I0 in (1e-4,1e-1):
            best=None
            for st in range(2):
                c=rng.normal(size=J)/np.arange(1,J+1)
                def fg(c):
                    h=1e-4; B=np.vstack([c,c+h*np.eye(J),c-h*np.eye(J)]); f=F(B,d,I0,j0,48,int(5*d)+80)
                    return f[0]/rho,(f[1:J+1]-f[J+1:])/(2*h)/rho
                o=minimize(fg,c,jac=True,method='BFGS',options=dict(maxiter=40,gtol=1e-5))
                if best is None or o.fun<best.fun: best=o
            print('zero-end' if zero else 'free-end','d=%g I=%g linear d^2rho=%.5f  min nonlinear (M/I)/rho=%.6f (fine grid %.6f)'%(d,I0,d*d*rho,best.fun,F(best.x[None],d,I0,j0,110,int(10*d)+200)[0]/rho),flush=True)
