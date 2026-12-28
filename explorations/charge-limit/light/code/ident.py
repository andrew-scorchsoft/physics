from hair import *
def stress(g,U,a,n=8.):
    # cubic coefficients in z at z=0; third z-derivative via Dz applied thrice
    sl=slice(2,9); zz=g.z[sl]; X=np.linalg.pinv(np.stack([zz**0,zz,zz**2,zz**3],1))[0]; V=U.copy(); V[...,[0,1,2,4]]-=1; c=np.einsum('j,ijf->if',X,V[:,sl]/zz[None,:,None]**3); r=g.R; rho=-np.einsum('j,ij->i',g.Dz[0],U[...,5])  # A_t=Q5/R, Z=zR -> dA/dZ=Q5_z/R^2
    with np.errstate(all='ignore'):
        q=c/r[:,None]**3; q0,q1,q2,q4=q[:,0],q[:,1],q[:,2],q[:,4]; rh=rho/r**2
        tr=q0+q1+q4+q2; ct,cr,cp=q0+q2/3,q1+q2/3,q4+q2/3
        y=g.y; dcr=np.zeros(g.ny)
        for i in range(1,g.ny-1):
            lo,hi,w1,w2=g.st[i]; lo2=max(lo,1);hi2=min(hi,g.ny-2); w=fornberg(y[i],y[lo2:hi2+1],1)[:,1]; dy=y[i]*(2-y[i]**2)*(1-y[i]**2)/2/r[i]; dcr[i]=w@cr[lo2:hi2+1]*dy
        mup=-n*a*r*(1+r*r)**(-n/2-1); lhs=3*(dcr+(cr-cp)/r); rhs=4*rh*mup
    return dict(r=r,trace=tr,ct=ct,cr=cr,cp=cp,rho=rh,lhs=lhs,rhs=rhs)
if __name__=='__main__':
    for f in sys.argv[1:]:
        d=pickle.load(open(f,'rb')); De=d.get('De',2); g=G2(d['nt'],d['y'],De,d.get('q',2.),d.get('al',1.5),prof=lambda R:(1+R*R)**(-4.)); s=stress(g,d['U'],d['a']); k=(s['r']>.2)&(s['r']<4)
        print(f,'a %.4f'%d['a'],'max|trace|/max|ct| %.1e'%(np.abs(s['trace'][k]).max()/np.abs(s['ct'][k]).max()),'max|div-force|/max|force| %.1e'%(np.abs((s['lhs']-s['rhs'])[k]).max()/np.abs(s['rhs'][k]).max()),'sign+ %.1e'%(np.abs((s['lhs']+s['rhs'])[k]).max()/np.abs(s['rhs'][k]).max()))
