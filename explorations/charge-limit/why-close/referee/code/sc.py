from bg import *
from numpy.polynomial import chebyshev as Ch
import time
def dense(G,v,x):
    return Ch.chebval(2*x-1,Ch.chebfit(2*G.X-1,v,G.nx-1))
def trap(G,u):
    ev=axis(G,u); T,A,B,At=[ev(u[k],0.) for k in(0,1,2,5)]
    Pf=lambda x:G.Lam*x/(1-x)*dense(G,At,x)/np.sqrt(dense(G,T,x))
    x=np.linspace(.02,.97,4000); p=Pf(x); j=np.argmax(p); from scipy.optimize import minimize_scalar
    r=minimize_scalar(lambda y:-Pf(y),bounds=(x[max(j-1,0)],x[min(j+1,3999)]),method='bounded',options=dict(xatol=1e-12)); xm=r.x; P0=-r.fun
    l=lambda x:np.log(G.Lam*x/(1-x)); l0=l(xm); X=lambda L:1/(1+G.Lam*np.exp(-L)); e=2e-3
    pl=[Pf(X(l0+k*e)) for k in(-2,-1,0,1,2)]
    d2=(-pl[0]+16*pl[1]-30*pl[2]+16*pl[3]-pl[4])/(12*e*e)
    hz=-d2/P0/dense(G,A,xm)
    # theta second deriv of P field at theta~0: P=rho*c*At/sqrt(T)
    XX=G.XX; sq=np.where(XX<1,1,0)
    At2=ev((u[5]*np.cos(G.TT)/np.sqrt(np.abs(u[0])))@G.D2t.T,0.); A1=ev(u[5]*np.cos(G.TT)/np.sqrt(np.abs(u[0])),0.)
    hp=-dense(G,At2,xm)/dense(G,A1,xm)/dense(G,B,xm)
    # |grad ln N|: N=sqrt(T)/rho -> dlnN/dl / sqrt A
    lN=lambda L:0.5*np.log(dense(G,T,X(L)))-L
    acc=abs((lN(l0+e)-lN(l0-e))/(2*e))/np.sqrt(dense(G,A,xm))
    return dict(P=P0,z=np.exp(l0),hz=hz,hp=hp,rhs=3-(1-P0**2)*acc**2,sum=hz+2*hp,acc=acc)
def thr(G,u,Del,k=3):
    T,A,B,F,S,At=u; TT=G.TT; X=G.XX; s,c=np.sin(TT),np.cos(TT); m2=Del*(Del-3)
    bd=np.isclose(TT,np.pi/2); c=np.where(bd,1.,c)
    lW=0.5*np.log(np.abs(T*A*B*S)); dl=lambda v:G.D1x@v; dt=lambda v:v@G.D1t.T
    hll=1/A; K=-F/A; hlt=s*K; htt=1/B+s*s*F*F/A
    Ll=dl(lW)-1; Lt=dt(lW)+2*s/c   # c/s part handled apart
    bl=dl(hll)+(c*K+s*dt(K))+hll*Ll+hlt*Lt+K*c
    bt=dl(hlt)+dt(htt)+hlt*Ll+htt*Lt+htt*c/s
    g1=Del*(1-2*X); g1p=-2*Del*X*(1-X); gt=-Del*s/c; gtp=-Del/c**2
    with np.errstate(all='ignore'): V=At**2*np.where(X<1-1e-13,G.rho,0)**2/T
    c0=hll*(g1**2+g1p)+2*hlt*g1*gt+htt*(gt**2+gtp)+bl*g1+bt*gt-m2/c**2
    co=[c0,2*hll*g1+2*hlt*gt+bl,2*hlt*g1+2*htt*gt+bt,hll,2*hlt,htt]
    M=sum(x.ravel()[:,None]*o for x,o in zip(co,G.ops)); Vv=V.ravel().copy()
    b=bd.ravel(); M[b]=G.ops[2][b]; Vv[b]=0
    sc=np.abs(M).max(1); lu=sl.lu_factor(M/sc[:,None]); 
    import scipy.sparse.linalg as ssl
    w=ssl.eigs(ssl.LinearOperator(M.shape,matvec=lambda x:-sl.lu_solve(lu,(Vv/sc)*x.ravel())),k=k,which='LM',return_eigenvectors=False)
    w=np.sort_complex(w)[::-1]; return np.sqrt(1/w[0]),w
if __name__=='__main__':
    Nx,Nt,Lam=int(sys.argv[1]),int(sys.argv[2]),float(sys.argv[3]); n=int(sys.argv[4]) if len(sys.argv)>4 else 8
    G=Grid(Nx,Nt,Lam); mu=lambda r:(1+r*r)**(-n/2.); u=np.zeros((6,G.nx,G.nt)); u[[0,1,2,4]]=1
    sch=[float(x) for x in sys.argv[5].split(',')]; hist=[]
    t=time.time()
    for a in sch:
        if len(hist)>=3:
            (a0,u0),(a1,u1),(a2,u2)=hist[-3:]
            g=u0*(a-a1)*(a-a2)/((a0-a1)*(a0-a2))+u1*(a-a0)*(a-a2)/((a1-a0)*(a1-a2))+u2*(a-a0)*(a-a1)/((a2-a0)*(a2-a1))
        elif len(hist)==1:
            g=u.copy(); g[5]*=a/hist[0][0]
        elif len(hist)==2:
            (a1,u1),(a2,u2)=hist; g=u2+(u2-u1)*(a-a2)/(a2-a1)
        else: g=u
        u,xi,st=solve(G,a,mu,g,verb=False); 
        if not st<1e-7: print('fail',a,st); sys.exit()
        hist.append((a,u))
    print(Nx,Nt,Lam,'a',a,'xi',xi,trap(G,u),round(time.time()-t))
    # secant to P=1
    for i in range(6):
        (a0,u0),(a1,u1)=hist[-2:]; p0,p1=trap(G,u0)['P'],trap(G,u1)['P']
        a=a1+(1-p1)*(a1-a0)/(p1-p0); g=u1+(u1-u0)*(a-a1)/(a1-a0)
        u,xi,st=solve(G,a,mu,g,verb=False); hist.append((a,u)); tr=trap(G,u)
        if abs(tr['P']-1)<1e-9: break
    print('a*',a,'xi',xi,'step',st,{k:round(float(v),6) for k,v in tr.items()},round(time.time()-t),flush=True)
    for D in (2,4,5,6,7):
        q,w=thr(G,u,D); print(D,'q/D',complex(np.round(q/D,6)),end='; ')
    print(round(time.time()-t),flush=True)
