from bres import *
f=sys.argv[1]
for nt,ny,al,yg in ((24,180,1.,(.6,.15,1.5)),(24,130,1.,(.6,.15,3.)),(24,250,1.,(.6,.15,1.5)),(24,180,1.,(.6,.3,1.))):
    g,U,p=refine(f,nt,ny,al,yg); print(f,nt,ny,al,yg,'%.6f'%p,flush=True)
    if g is not None and ny==250:
        R=g.R[1:-1]; q=np.einsum('j,ij->i',g.Dz[0],U[1:-1,:,5]); w=q*(1+R*R)**-4.; print('R range',R.min(),R.max(),'w ends',w[0],w[-1])
