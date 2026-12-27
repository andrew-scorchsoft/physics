import numpy as np
from scipy.linalg import cholesky_banded
def fem(k,K,n=256,eps=1e-7):
  d=3-k; j=2/d-1/(d+.5)
  X=np.geomspace(eps,1,n+1); dx=np.diff(X); mtx=np.zeros((6,3*n+3)); I=np.eye(3)
  for w0 in [.5-.5/np.sqrt(3),.5+.5/np.sqrt(3)]:
    x=(X[:-1]+dx*w0)[:,None]; C=2-x**.5; q=j*x**k; v=q-x**3*(2/d-x**.5/(d+.5)); S=4*k/x**2; u=.5/x**.5; t2=u*q; m=K**2/q; D=K**2+x*q*C; H=D/q
    E=S*m*(1-x**3*S*C/(2*H)-v*S/H+S*v*(x**2*m*S+2*x**2*u+2*m)/(8*H**2))
    y,z,g=np.hstack([(1-w0)*I,w0*I]); yp,zp,gp=[a/dx[:,None] for a in np.hstack([-I,I])]
    w=(K**2*g-x*t2*z)/D
    def out(a,b=None):
       return a[:,:,None]*(a if b is None else b)[:,None,:]
    A=v[...,None]*(S[...,None]*out(yp+w/2)+(t2/K**2)[...,None]*out(zp+w-x*K**2*S/(2*D)*y)+out(gp+t2/D*z+q*C/D*g+K**2*S/(2*D)*y))
    A+=out(((1+2*k)*u+E)*y,y[None,:])+out(u*z,z[None,:])+out(H*w,w)
    B=out( (k-.5)*u*z+(.5*x*x*S*C-x*S*S*m*v/(8*H))*w, y[None,:])
    A=(A+B+B.transpose(0,2,1))*dx[:,None,None]/2
    for i in range(6):
      for l in range(i+1):
        mtx[i-l,l:3*n+l:3]+=A[:,i,l]
  mtx=mtx[:,3:]
  scale=np.sqrt(abs(mtx[0])); mtx/=scale
  for i in range(6): mtx[i,:len(scale)-i]/=scale[i:]
  return mtx
if __name__=='__main__':
  for k in [.24,.1,.03,.01,.001,.00001,1e-8]:
    neg=[]
    for K in np.geomspace(1e-5,1e5,101):
      A=fem(k,K)
      try: cholesky_banded(A,lower=True)
      except np.linalg.LinAlgError:neg.append(float(K))
    print('k=',k,'failed Cholesky at',neg,flush=True)
