"""Krylov-size convergence of W_xx, row sums (method 2) at large N."""
from lancz import *
for dim,m2,N,ms in ((4,0.,50000,(75,150,300)),(4,1.,50000,(75,150,300)),(4,0.,100000,(150,300)),(2,.04,16000,(200,400,800)),(2,.04,64000,(300,800,1500))):
    X,T=diamond(dim,N,np.random.default_rng([dim,N,0])); 
    if dim==2: X=X[np.argsort(X[:,0]+X[:,1])]
    op=Sk(X,dim,m2,1); x=np.argmin((X**2).sum(1)); e=np.zeros(len(X)); e[x]=1
    print(dim,m2,N,[(m,"Wxx %.5f sum3 %.5g sum4 %.5g"%(W[x].real,(W**3).real.sum(),(W**4).real.sum())) for m in ms for W in [Wcol(op.D,e,m)]],flush=True)
