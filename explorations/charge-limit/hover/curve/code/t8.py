from hv import *
np.set_printoptions(linewidth=200,precision=3,suppress=True)
G,q,a,z=load(sys.argv[1])
for nm in ('N2','E1','E2','F2'):
    e=G.els[nm]; U=q[nm].reshape(e.nx,e.ny,6); print(nm,'s',e.Y1.reshape(e.nx,e.ny)[:,0][::2])
    for f in (0,1,2,5): print('  axis',f,U[:,-1,f][::2])
    print(' xi',np.sqrt(np.abs(np.nan_to_num(eom.aux(*G.jets(e,q[nm]))[0]))).reshape(e.nx,e.ny)[::2,1:-1:3].T)
