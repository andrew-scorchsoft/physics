from hv import *
np.set_printoptions(linewidth=200,precision=2)
G,q,a,z=load(sys.argv[1])
def cheb(e,u):
    f=u.reshape(e.nx,e.ny)
    Tx=np.polynomial.chebyshev.chebvander(e.x,e.nx-1); Ty=np.polynomial.chebyshev.chebvander(e.y,e.ny-1)
    return np.linalg.solve(Tx,f)@np.linalg.inv(Ty).T
for nm in G.names:
    e=G.els[nm]
    for f in (0,1,2,5):
        C=np.abs(cheb(e,q[nm][:,f])); print(nm,f,'x',C.max(1)[::3],'y',C.max(0)[::3])
for nm in ('E2','F2'):
    e=G.els[nm]; 
    for f in range(6): print(nm,f); print(q[nm][:,f].reshape(e.nx,e.ny)[::3,::4])
