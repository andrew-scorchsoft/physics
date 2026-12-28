from sc import *
src=open('fine.py').read(); exec(src[src.index("def bary"):src.index("Nx,Nt=int")]); 
def ray(G,u,Del,nb=(16,12),nq=(160,80)):
    y=np.concatenate([G.yh,-G.yh]); o=np.argsort(y); w=cw(len(y))
    gx,wx=np.polynomial.legendre.leggauss(nq[0]); X=(gx+1)/2; wx=wx/2
    gt,wt=np.polynomial.legendre.leggauss(nq[1]); ka=float(os.environ.get('KA','2.5')); yy=(gt+1)/2; th=np.pi/2*np.sinh(ka*yy)/np.sinh(ka); wt=wt/2*np.pi/2*ka*np.cosh(ka*yy)/np.sinh(ka)
    Mx=bary(G.X,cw(G.nx),X); Mt=bary(y[o],w,yy)
    T,A,B,F,S,At=[Mx@np.concatenate([f,f],1)[:,o]@Mt.T for f in u]
    s,c=np.sin(th)[None],np.cos(th)[None]; XX=X[:,None]; rho=G.Lam*XX/(1-XX); jac=1/(XX*(1-XX))
    W=np.sqrt(T*A*B*S)/rho*s*jac*wx[:,None]*wt[None]   # *c^-4
    hll,hlt,htt=1/A,-s*F/A,1/B+s*s*F*F/A
    bx=[Ch.Chebyshev.basis(k)(2*X-1) for k in range(nb[0])]; dbx=[2*Ch.Chebyshev.basis(k).deriv()(2*X-1) if k else 0*X for k in range(nb[0])]
    by=[Ch.Chebyshev.basis(2*k)(yy) for k in range(nb[1])]; dy=1/(np.pi/2*ka*np.cosh(ka*yy)/np.sinh(ka))
    dby=[Ch.Chebyshev.basis(2*k).deriv()(yy)*dy if k else 0*yy for k in range(nb[1])]
    pf=(4*XX*(1-XX)*c)**Del; g1=Del*(1-2*XX); gt=-Del*s/c
    P=[];PL=[];PT=[]
    for i in range(nb[0]):
        for j in range(nb[1]):
            b=bx[i][:,None]*by[j][None]; P.append((pf*b).ravel())
            PL.append((pf*(g1*b+XX*(1-XX)*dbx[i][:,None]*by[j][None])).ravel()); PT.append((pf*(gt*b+bx[i][:,None]*dby[j][None])).ravel())
    P,PL,PT=map(np.array,(P,PL,PT)); m2=Del*(Del-3)
    k=lambda a,w,b:(a*w.ravel())@b.T
    K=k(PL,W*hll/c**2,PL)+k(PT,W*htt/c**2,PT)+k(PL,W*hlt/c**2,PT)+k(PT,W*hlt/c**2,PL)+m2*k(P,W/c**4,P)
    V=k(P,W/c**2*At**2*rho**2/T,P)
    # regularise by K-orthonormalisation
    e,U=np.linalg.eigh((K+K.T)/2/np.sqrt(np.outer(np.diag(K),np.diag(K)))); D=1/np.sqrt(np.diag(K)); keep=e>1e-10*e.max(); Z=(D[:,None]*U[:,keep])/np.sqrt(e[keep])
    return 1/np.sqrt(np.linalg.eigvalsh(Z.T@V@Z).max())
if __name__=='__main__':
    for f in sys.argv[1:]:
        a,b,L=f[1:-4].split('_'); G=Grid(int(a),int(b),float(L)); u=np.load(f)
        for nb in ((10,8),(16,12),(22,16)): print(f,nb,[round(ray(G,u,D,nb)/D,6) for D in (2,4,5,6,7)],flush=True)
