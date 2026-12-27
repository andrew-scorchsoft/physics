from fd2 import *; import time
A=np.random.rand(1500,1500)
for k in range(3):
    t=time.time(); A@A; e=time.time()-t; t=time.time(); np.linalg.solve(A,A); print('gemm GF',2*1.5**3/e,'solve GF',8/3*1.5**3/(time.time()-t))
g=G2(20,ygrid(61),2,2.); U=g.ads(); 
t=time.time(); R,d,c=g.F(U,1.,True); print('eval',time.time()-t); t=time.time(); X=g.btsolve(c,np.ones((g.n,2))); print('lu',time.time()-t)
import cProfile; cProfile.run('g.btsolve(c,np.ones((g.n,2)))',sort='tottime')
