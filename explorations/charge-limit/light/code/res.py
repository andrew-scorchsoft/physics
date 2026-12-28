from light import *
def err(b):
    g=b.g; U=b.U; N=2*g.nt-1; vf=np.cos(np.pi*np.arange(N+1)/N); B=np.linalg.inv(np.cos(np.outer(np.arccos(vf),np.arange(N+1))))
    V=np.concatenate([U,U[:,::-1]],1); c=np.abs(np.einsum('ij,kjf->kif',B,V))[1:-1]; tail=c[:,-6:].max((0,1))
    U1,U2=g.ds(U); y=g.y; e=np.zeros(nf); pos=np.zeros(nf)
    for i in range(6,g.ny-6):
        c1=fornberg(y[i],y[i-3:i+4],2); gg=y[i]*(2-y[i]**2)*(1-y[i]**2)/2; D=np.abs(np.tensordot(-c1[:,1]*gg,U[i-3:i+4],1)-U1[i]).max(0); m=D>e; e[m]=D[m]; pos[m]=y[i]
    return tail,e,pos
if __name__=='__main__':
    np.set_printoptions(precision=1,linewidth=160)
    for f in sys.argv[1:]:
        b=Br.load(f,'x'); t,e,p=err(b); print(f,'ang tail',t,'\n  rad d1 err',e,'\n  at y',np.round(p,2))
        _,d=b.g.F(b.U,b.a); K=kret(d).reshape(b.g.ny-2,b.g.nt-1); y=b.g.y[1:-1]; k=K.max(1); m=y[k>.5*k.max()]; print('  K half width y',m.min(),m.max(),'dy',np.diff(b.g.y).min(), 'K angular',np.round(b.g.th[1:][K[k.argmax()]>.5*k.max()],3)); x=np.abs(d['xi2']).reshape(K.shape); j=np.unravel_index(x.argmax(),x.shape); print('  xi2 at y %.3f th %.3f'%(y[j[0]],b.g.th[1:][j[1]]))
