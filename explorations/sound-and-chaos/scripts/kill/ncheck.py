# general-n check of n cs^2=1+minE/(nC0): weak source, minE by FE versus the independent T(b_h) result of pert_source.py (a I1/(d I2))
import numpy as np
from scipy.special import hyp2f1
src=open('bump.py').read().split("print('n")[0]; exec(src)
ref={(2,1.0):1.593375,(3,1.0):1.403727,(4,1.0):1.306549,(3,.5):1.178474,(4,1.45):1.489884}
for (n,s),r in ref.items():
    d=n+1;A=s/d
    def e(b):
        b=np.maximum(b,3e-3); x=1-b**d
        return s*b**s*hyp2f1(A,A,1,x)-b**s*d*b**d*A*A*hyp2f1(A+1,A+1,2,x)
    amp=1e-3
    def u(b): v=amp*e(b)**2/(2*n); return np.where(b>3e-3,v,v*(b/3e-3)**(2*s))
    v,cs,neg,a,mm,z=run(n,u,20000); print(n,s,'FE ratio (1-n cs2)/<u> = %.5f   independent %.5f  neg %d'%((1-n*cs)/a,r,neg))
