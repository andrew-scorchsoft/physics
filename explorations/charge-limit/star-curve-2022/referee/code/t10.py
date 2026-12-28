"""cores sitting exactly on the BF line nu^2=0 : psi ~ e^{-t/2}(A+B t); z=B/(A+Bt) at end. e is free. z=0 is the end of the pure-fast branch;
z>0 (nodeless, slow log mode present) => endless nodeless throat reached as half-wave limit"""
from t5 import *
def right_z(z):
    def g(y,e):
        r,w,s,p,b,E,k=y;x=np.sqrt((-1+np.sqrt(1-4*LAM*AL*(r*r*E/e)**2))/(-2*LAM));f,k2,nu2=nh(x,e)
        return np.array([w,p+(.5-z)*k2*s,nu2])
    return g
for L in ((60,120) if __name__=="__main__" else ()):
  _,n0,Z=pickle.load(open('../out/crit.pkl','rb'));n=int(L*40);Z=ext(Z,L,n,Z[-1]) if L!=60 else np.concatenate([np.array([np.interp(np.linspace(0,L,n+1),np.linspace(0,Z[-2],n0+1),Z[:-2].reshape(-1,7)[:,j]) for j in range(7)]).T.ravel(),[L,Z[-1]]])
  I=Int(L,n);q=np.zeros(7*(n+1)+2);q[-2]=1
  zmax=1/(L/1.73); 
  for fr in (0,.2,.5,.7,.8,.9,1.,1.03,1.05,1.08,1.1,1.12,1.14,1.16,1.18,1.2):
    P=BVP(mesh(n),right_z(fr*zmax));W=P.solve(Z,lambda X:([X[-2]-L],q[None]),maxit=30,damp=.3)
    if W is None: print('fail',fr);break
    Z=W;o=I.obs(Z);t=L*o['kex'];z=fr*zmax;c=(1/z-t) if z else np.inf
    print(L,'z=%.5f'%z,'t_end=%.2f'%t,'c=1/z-t=%.3f'%c,' '.join(f"{k}={o[k]:.9g}" for k in('e','x','xBF','nu2','psi0','b0','nod') if k in o),flush=True)
