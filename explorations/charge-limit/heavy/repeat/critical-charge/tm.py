from fc import *
import resource
P,u,a,q2,T,q=loadf('fold_D6a_0.9912_r1.npz'); b=np.random.RandomState(0).randn(u.size,2); t=time.time(); _,J,_=P.pt(u,q2+.05); f=P.factorL(J); x=P.solveL(f,b); m=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1e6; t1=time.time(); rows,_,_,_=P.system(u,a,q2+.05); y=P.solve(P.factor(rows),b); print('light',t1-t,'s',m,'GB; full',time.time()-t1,'s',resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1e6,'rel diff',np.abs(x-y).max()/np.abs(y).max())
