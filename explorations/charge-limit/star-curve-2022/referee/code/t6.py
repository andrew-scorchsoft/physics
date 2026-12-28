"""end of the endless-throat curve: impose nu(x,e)=nu0 and pure fast mode; e free. nu0 may pass through 0."""
from t5 import *
def right_nu(nu0):
    def g(y,e):
        r,w,s,p,b,E,k=y
        x=np.sqrt((-1+np.sqrt(1-4*LAM*AL*(r*r*E/e)**2))/(-2*LAM))
        f,k2,nu2=nh(x,e);return np.array([w,p+(.5+nu0)*k2*s,nu2-nu0**2])
    return g
def solve_nu(X,nu0,L,n,**k):
    P=BVP(mesh(n),right_nu(nu0));q=np.zeros(7*(n+1)+2);q[-2]=1
    return P.solve(X,lambda Z:([Z[-2]-L],q[None]),**k),P
if __name__=='__main__':
  for L2,n2 in((100,3000),(100,6000),(200,6000)):
    I=Int(L2,n2);Z=ext(X,L2,n2,.45)
    for e in(.45,.455,.46,.4625): Z=I.at(Z,e,maxit=30,damp=.5)
    for nu0 in(.035,.02,.01,.005,0,-.005,-.01,-.02):
        W,P=solve_nu(Z,nu0,L2,n2,maxit=30,damp=.5)
        if W is None: print('fail',nu0);break
        Z=W;o=I.obs(Z);print(L2,n2,nu0,' '.join(f"{k}={o[k]:.9g}" for k in('e','x','nu2','psi0','b0','psimid')),flush=True)
        if nu0==0: pickle.dump((L2,n2,Z),open('../out/crit.pkl','wb'))
