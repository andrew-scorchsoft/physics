"""core exactly at x=x_BF(e), e fixed, scalar log-derivative free -> output z and c=1/z-t."""
from t10 import *
def rfree(y,e):
    r,w,s,p,b,E,k=y;x=np.sqrt((-1+np.sqrt(1-4*LAM*AL*(r*r*E/e)**2))/(-2*LAM));f,k2,nu2=nh(x,e)
    return np.array([w,nu2])
if __name__=='__main__':
  L=90;n=3600
  _,n0,Z=pickle.load(open('../out/crit.pkl','rb'));Z=np.concatenate([np.array([np.interp(np.linspace(0,L,n+1),np.linspace(0,Z[-2],n0+1),Z[:-2].reshape(-1,7)[:,j]) for j in range(7)]).T.ravel(),[L,Z[-1]]])
  P=BVP(mesh(n),rfree);q=np.zeros((2,7*(n+1)+2));q[0,-2]=1;q[1,-1]=1
  T=lambda X,e,**k:P.solve(X,lambda V:([V[-2]-L,V[-1]-e],q),maxit=25,**k)
  Zo=None;eo=None
  for e in [.46393,.464,.4641,.4642,.4643,.4644,.4645,.4646,.4647,.4648,.4649,.465]+list(np.arange(.46502,.4654,.00002))+list(np.arange(.4654,.465465,.000005))+list(np.arange(.465466,.4654745,.000001)):
    W=T(Z,e,damp=.2)
    if W is None: print('fail',e);break
    Zo,eo=Z,Z[-1];Z=W;Y=Z[:-2].reshape(-1,7).T;x=rthroat(e,Y[:,-1]);f,k,n2=nh(x,e)
    out=[]
    for jj in(int(n*.6),int(n*.8),n):
        z=Y[3,jj]/Y[2,jj]/k+.5;out.append(1/z-jj/n*L*k)
    print('e=%.6f x=%.6f xBF=%.6f psi0=%.6f b0=%.6f'%(e,x,xBF(e),Y[2,0],Y[4,0]),'c at 3 depths',['%.3f'%o for o in out],'nod',int((np.diff(np.sign(Y[2]))!=0).sum()),flush=True)
