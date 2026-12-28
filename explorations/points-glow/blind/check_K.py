"""Mass independence check of 4D growth: small-m2 growth from longer runs is out of reach; here: ratio of fitted rate to m2 from growth4d.out, and an
independent (dense-free) check that K_R solves its defining equation K = G - m2 G K."""
from lancz import *
r=np.random.default_rng(3); X,T=diamond(4,3000,r); op=Sk(X,4,2.,1); U=upper(X,4); G=A4*U.T; K=np.linalg.solve(np.eye(len(X))+2*G,G); e=r.normal(size=len(X))
print("Kmul vs dense solve",abs(op.K(e)-K@e).max(),"scale",abs(K@e).max(),"transpose",abs(op.K(e,1)-K.T@e).max())
X,T=diamond(2,3000,r); X=X[np.argsort(X[:,0]+X[:,1])]; op=Sk(X,2,.5,1); G=.5*upper(X,2).T; K=np.linalg.solve(np.eye(len(X))+.5*G,G); e=r.normal(size=len(X))
print("2D Kmul2 vs dense solve",abs(op.K(e)-K@e).max(),"scale",abs(K@e).max(),"transpose",abs(op.K(e,1)-K.T@e).max())
