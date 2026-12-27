from star_src import *
from scipy.optimize import minimize_scalar
for f in sys.argv[1:]:
    s=Opt(f); N=lambda Z:float(np.sqrt(s.sp[0].ev(np.log(Z),0.))/Z); Zz=np.linspace(1.2,3,1801); Nv=np.array([N(z) for z in Zz]); i=[j for j in range(1,len(Zz)-1) if Nv[j]<Nv[j-1] and Nv[j]<Nv[j+1]]
    if not i: print(f,'no N minimum'); continue
    z0=minimize_scalar(N,bounds=(Zz[i[0]-1],Zz[i[0]+1]),method='bounded',options=dict(xatol=1e-10)).x; g=np.sqrt(s.sp[1].ev(np.log(z0),0))/z0
    m=(Zz>z0-.5)&(Zz<z0+.5); w=np.gradient(np.gradient(Nv,Zz),Zz)[i[0]]; prop=np.sqrt(s.sp[1].ev(np.log(Zz),0*Zz))/Zz; ell=np.r_[0,np.cumsum((prop[1:]+prop[:-1])/2*np.diff(Zz))]; hw=np.where(s.Phi.ev(np.log(Zz),0*Zz)>.5*s.Phi.ev(np.log(z0),0))[0]
    print(f,'a=%.4f N min %.4f at Z=%.4f, proper dl/dZ=%.2f, proper HWHM of scalar %.3f (Z %.3f-%.3f), dtau osc freq sqrt(N N\'\')/gl=%.3f'%(s.a,Nv[i[0]],z0,g,(ell[hw[-1]]-ell[hw[0]])/2,Zz[hw[0]],Zz[hw[-1]],np.sqrt(w*Nv[i[0]])/g),flush=True)
    al,o,te=fan(s,z0,n=41,T=25.); cr=0; ax=0
    for i in range(len(o)):
        ax+=(o[i].y[0]<-1e-9).any()
        if i+1<len(o):
            m=min(o[i].y.shape[1],o[i+1].y.shape[1]); A,B=o[i].y[:,:m],o[i+1].y[:,:m]; w=np.gradient(A[1])*(B[0]-A[0])-np.gradient(A[0])*(B[1]-A[1]); cr+=(w[5:]<0).any()
    print('  crossings: axis %d neighbour %d of %d'%(ax,cr,len(o)),'boundary hits (angle,t,r):',[(round(float(np.degrees(al[i])),1),round(float(k.t[-1]),2),round(float(k.y[0][-1]),2)) for i,k in enumerate(o) if k.status==1][:12])
    print('  others at t=25 (angle,r,Z):',[(round(float(np.degrees(al[i]))),round(float(k.y[0][-1]),1),round(float(k.y[1][-1]),1)) for i,k in enumerate(o) if k.status!=1][::4],flush=True)
