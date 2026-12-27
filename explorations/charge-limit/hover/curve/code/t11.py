from hv import *
np.set_printoptions(linewidth=200,precision=3,suppress=True)
G,q,a,z=load(sys.argv[1])
for nm in ('N2','E1','E2','O2','B0_2','B1_2'):
    e=G.els[nm]; U=q[nm].reshape(e.nx,e.ny,6)
    for f in (0,1,2,4,5): print(nm,f,U[:,-1,f][::3], '| mid-x vs psi', U[e.nx//2,:,f][::2])
