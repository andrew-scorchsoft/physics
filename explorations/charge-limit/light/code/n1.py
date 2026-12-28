# n=1 edge field mu=a/sqrt(1+r^2): horizon row solved from the equations themselves. Start from a quasi-static guess built from scale-invariant states.
import light; from light import *; from search import setspec
def rowsolve(g,a,u0,itmax=30,verb=0):
    """scale-invariant state for mu=a/r in the 2D code's gauge: Newton on the last row alone (needs g.ir)"""
    U=np.repeat(u0[None],g.ny,0).copy(); mu=g.mu.copy(); g.mu=np.full(g.ny,1.); 
    try:
        for it in range(itmax):
            U[:]=U[-1]; R,d,c=g.F(U,a,True); B=g.rowblocks(c,g.ny-1)[0][1]; r=np.zeros((g.nt,nf)); D=g.ads()[-1]; D[:,5]=a; r[0]=U[-1,0]-D[0]; r[1:]=R[-1,1:]
            sc=1/np.abs(B).max(1); dx=np.linalg.solve(B*sc[:,None],-(r.ravel()*sc)).reshape(g.nt,nf); st=np.abs(dx).max(); U[-1]+=min(1,.3/st)*dx
            if verb: print('   row',it,st)
            if st<1e-9: return U[-1].copy()
    finally: g.mu=mu
    return None
def rowmode(g,a,u):   # seed: add scalar bump
    v=u.copy(); v[:,6]=.5*g.z; v[0,6]=0; return v
if __name__=='__main__':
    from ir1 import solve
    light.NN=1; q=2.*float(os.environ.get('RQ','1')); g=mk(12,int(os.environ.get('NT',30)),2.6,(.6,.3,.5),q=q); print('pw',g.pw,'mu end',g.mu[-3:])
    u=g.ads()[-1]; T={}
    for a in np.arange(.05,.66,.05): u=rowsolve(g,a,u); T[a]=u; assert u is not None,a
    print('bare a .65 A on axis',u[:,5]@g.wax); u=rowsolve(g,.75,rowmode(g,.75,u)); print('hair a .75:',None if u is None else (u[:,6]@g.wax,'xi2',g.irxi)); H={.75:u}
    for a in np.arange(.8,1.81,.05): u=rowsolve(g,a,u); assert u is not None,a; H[a]=u
    v=H[.75]
    for a in (.72,.7,.68,.66,.64,.63,.62): v=rowsolve(g,a,v); assert v is not None,a; H[a]=v
    from ir1 import shoot
    for a in (.7,1.,1.5): k=min(H,key=lambda x:abs(x-a)); print('2D row a %.3f scalar on axis %.6f'%(k,H[k][:,6]@g.wax),'xi2 %.1e'%0)
    pickle.dump(dict(T=T,H=H,al=g.al,nt=g.nt,q=q),open('sol/n1rows.pkl','wb'))
