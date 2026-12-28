# same solution (Delta 2, a=9, q=.98246, second branch) in the first discretisation: G by nonlinear inverse iteration, then gauge check of the mode
from conv import *
from growth import newt
import modecheck
P,u,a,q2=sv.load(CR+'l/sol_A9._010.npz'); u=u.copy(); u[...,2]*=np.exp(.5*u[...,4]); P.setref(u); 
for it in range(2):
    P.setref(u); u,ok=P.newton(u,a,q2); print('newton',ok,np.abs(P.diag(u,q2)['xi2'][2:-2,2:]).max(),flush=True)
b=tob(P,u,a,q2); print('a',a,'rq',np.sqrt(q2)/P.Dl,'Phi',b.Phi,'K',b.K,flush=True)
o=Op(b.g,b.U,b.a,b.v); G=newt(o,0,float(sys.argv[1])); print('first method G',G,'last change',o.dG,flush=True)
print('gauge check',modecheck.check(o,0,'all',o.x,G))
