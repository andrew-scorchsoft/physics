from nh import *
for nt,ny in ((16,40),(24,60),(24,90)):
    rh=.4;Qf=.35; b=Qf**2/rh**2; g=HN(nt,ny,6,6.,rh,b,1.,0.,ep=1.); R=g.R[:,None]; c=g.c[None]; s2=1-c*c; N1=(1+R*R*s2)/(np.sqrt(1+R*R)+R*c)+(rh/R)**6*R*c
    U=g.ads(); U[:-1,:,0]=(1+R*R)/N1**2; U[-1,:,0]=1/(1-g.c)**2; U[:-1,:,5]=Qf/rh*(1-rh/R)/g.y[:-1,None]**2; U[-1,:,5]=Qf/rh
    J=g.jets2(U); vv=np.moveaxis(J[:,:-1],3,1).reshape(6,nf,-1); w=vv.copy(); w[:,5:]=0; _,d=eqsG(g.P,w,6.,6.,None); F,_=eqsG(g.P,vv,6.,6.,(d['G'],d['dG'])); FF=np.abs(F.reshape(7,ny-1,nt)); K=kret(d).reshape(ny-1,nt)
    M=.5*(rh+rh**3+Qf**2/rh); Kx=lambda r:24+48*M*M/r**6-96*M*Qf**2/r**7+56*Qf**4/r**8
    print(nt,ny,'rows0-3',FF[:,:4].max((1,2)),'mid',FF[:,4:ny//2].max((1,2)),'Kret err',np.abs(K[:ny//2,nt//2:]/Kx(R[:ny//2])-1).max())
