from bg import *
import time
G=Grid(int(sys.argv[1]),int(sys.argv[2]),1.0); mu=lambda r:(1+r*r)**-4.
u=np.zeros((6,G.nx,G.nt)); u[[0,1,2,4]]=1
for a in [1,3,5]:
    t=time.time(); u,x,s=solve(G,a,mu,u); print(a,'xi',x,'T min',u[0].min(),time.time()-t,flush=True)
