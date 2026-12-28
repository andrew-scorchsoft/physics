import numpy as np
from scipy.special import j0
rng=np.random.default_rng(1)
def lag(m,x):
    a,b=np.ones_like(x),1-x
    if m==0:return a
    for k in range(1,m): a,b=b,((2*k+1-x)*b-k*a)/(k+1)
    return b
def gl(a,b,N,p=20):
    x,w=np.polynomial.legendre.leggauss(p); e=np.linspace(a,b,N+1); h=np.diff(e)/2
    return ((e[:-1]+h)[:,None]+h[:,None]*x).ravel(),(h[:,None]*w).ravel()
def neg(h,m,c):
    # effective cut-off: the block factors and the noise both decay
    X=min(8/c,np.sqrt(4*(40+4*m*len(h))/np.sum(h))); Rm=8*np.sqrt(np.sum(h)*(m+1)/1.0+c*c)+2*np.sqrt(np.max(h)*(2*m+2))
    xi,w=gl(0,X,int(X*Rm/20)+20); F=np.exp(-c*c*xi**2/2)
    for a in h: F=F*lag(m,a*xi**2/2)*np.exp(-a*xi**2/4)
    R,wr=gl(0,Rm,int(X*Rm/20)+20)
    W=np.concatenate([j0(np.outer(r,xi))@(F*xi*w) for r in np.array_split(R,20)])
    return (W*R*wr).sum(),(np.maximum(-W,0)*R*wr).sum()
for c in (.05,.01):
 for m in (1,3):
  for l in (1,2,3,4,6,8,16):
    r=np.array([neg(np.abs(rng.standard_normal(l))/(2*np.sqrt(l)),m,c) for _ in range(20)])
    print("c",c,"Fock",m,"l",l,"max|mass-1| %.1e mean neg %.2e"%(np.abs(r[:,0]-1).max(),r[:,1].mean()),flush=True)
