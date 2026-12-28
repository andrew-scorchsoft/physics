from dt import *
f,eps,hs,nc=sys.argv[1],float(sys.argv[2]),float(sys.argv[3]),int(sys.argv[4])
P0,u0,a,q2=old.load(f); u0=u0.copy(); u0[...,2]*=np.exp(.5*u0[...,4]); smp=sample_old(P0,u0); z0=float(sys.argv[5])
P=Disc(nR=int(round(np.arcsinh(1/eps)/hs))+8,nc=nc,z0=z0,eps=eps,n=3.,Dl=8.); u=P.build(smp); P.c7=.02
V=lg.legvander(P.y,P.nc-1); print('tails',[ '%.0e'%np.abs(np.linalg.solve(V,u[:,:,k].T))[-3:].max() for k in range(7)]); print('u2 by R',np.abs(u[...,2]).max(1)[:8].round(3)); print('c=-1 col',u[0,:,2].round(3)); print(u[8,:,2].round(3))
r,J,_,_=P.resj(u,a,q2); print(np.abs(r).max((1,2))[::4].round(1))
