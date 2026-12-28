"""Check method 2 against method 1, all cases, same sprinkling."""
from lancz import *
for dim in (4,2):
  for m2 in (0,.25,1.):
    r=np.random.default_rng([dim,3000,0]); X,T=diamond(dim,3000,r)
    if dim==2: X=X[np.argsort(X[:,0]+X[:,1])]
    R,D,l=SJ(KA(upper(X,dim),dim,m2)); op=Sk(X,dim,m2); x=len(X)//2
    e=np.eye(len(X))[x]; print("dim",dim,"m2",m2,"D err",abs(D[:,x]-op.D(e)).max(),"lammax",l[-1],"lam mean",l.mean())
    for m in (60,120,240):
        W=Wcol(op.D,e,m); print("  m",m,"Wxx",W[x].real,"exact",R[x,x],"| row sum k=3",(W**3).real.sum(),rew(R[:,x],D[:,x],3).sum(),"k=4",(W**4).real.sum(),rew(R[:,x],D[:,x],4).sum())
