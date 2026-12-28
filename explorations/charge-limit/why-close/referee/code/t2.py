from bg import *
import time,pickle
Nx,Nt,Lam=int(sys.argv[1]),int(sys.argv[2]),float(sys.argv[3]); G=Grid(Nx,Nt,Lam); mu=lambda r:(1+r*r)**-4.
def P(G,u):
    ev=axis(G,u); T=ev(u[0],0.); A=ev(u[5],0.)
    from numpy.polynomial import chebyshev as Ch
    x=np.linspace(0.002,0.998,2000); 
    def I(v):
        c=Ch.chebfit(2*G.X-1,v,G.nx-1); return Ch.chebval(2*x-1,c)
    p=Lam*x/(1-x)*I(A)/np.sqrt(I(T)); j=np.argmax(p); return p[j],Lam*x[j]/(1-x[j])
if __name__=='__main__':
    u=np.zeros((6,G.nx,G.nt)); u[[0,1,2,4]]=1; pr=None;ap=0
    for a in [float(x) for x in sys.argv[4].split(',')]:
        t=time.time(); g=u.copy() if pr is None else u+(u-pr)*(a-ap)/(ap-app)
        n,x,s=solve(G,a,mu,g,verb=False)
        print(a,'step',s,'xi',x,'T min',n[0].min(),'P',P(G,n),round(time.time()-t,1),flush=True)
        if not s<1e-7: break
        app,pr,u,ap=ap,u,n,a
        if a==0.5: pr=None
        pickle.dump((a,u,Nx,Nt,Lam),open(f'bg_{Nx}_{Nt}_{Lam}_{a}.pkl','wb'))
