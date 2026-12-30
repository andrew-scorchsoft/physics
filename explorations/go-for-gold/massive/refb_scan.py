"""Does the finite-s0 exclusion cover every coupling and mass ratio? For a fixed functional the action is an exact quadratic in (x, beta_-), and beta_+ has been cancelled,
so each certificate covers a whole patch of the (x, beta_-) plane; patches are stacked until nothing is left on a fine grid (step .01 in x, .02 in beta_-, |beta_-|<=40; beyond that the quadratic term decides)."""
import numpy as np,sys,time;import refb_finite as F
def patch(y,T,log,s0,X,BM):
    # interpolate the quadratic exactly from 3x3 samples
    xs=[0.,.5,1.];bs=[-1.,0.,1.];V=np.array([[F.low(T,a,log,b,s0)[0]@y for b in bs] for a in xs])
    Lg=lambda p,z:np.array([np.prod([(z-p[j])/(p[i]-p[j]) for j in range(3) if j!=i],0) for i in range(3)])
    # degree check: action is degree 2 in x and 2 in beta_- 
    t=F.low(T,.23,log,2.7,s0)[0]@y;assert abs(np.einsum('i,ij,j',Lg(xs,.23),V,Lg(bs,2.7))-t)<1e-6*(1+abs(V).max()),(t,)
    return np.einsum('ia,ij,jb->ab',Lg(xs,X),V,Lg(bs,BM)),(np.einsum('ia,ij,j->a',Lg(xs,X),V,[.5,-1,.5]))
def cover(T,s0,log,nmax=40):
    X=np.arange(0,1.0001,.01);BM=np.concatenate([np.arange(-40,-6,.25),np.arange(-6,6,.02),np.arange(6,40.1,.25)]);best=np.full((len(X),len(BM)),np.inf);far=np.zeros((len(X),2),bool);n=0
    cx,cb=.5,0.;fail=[]
    while n<nmax:
        tot,mar,y=F.solve(T,s0,cx,log,cb);n+=1
        if not(tot<0 and mar>=0): fail.append((round(cx,2),round(cb,2),round(float(tot),3)));break
        p,q=patch(y,T,log,s0,X,BM);best=np.minimum(best,p)
        left=np.argwhere(best>=0)
        if not len(left): break
        # next centre: the uncovered point nearest to beta_-=0, x=.5
        d=abs(BM[left[:,1]])+2*abs(X[left[:,0]]-.5);i=left[d.argmin()];cx,cb=X[i[0]],BM[i[1]]
    return n,(best<0).mean(),fail,best.max(),'beta_-^2 coefficient, largest over x: %.3g'%q.max()
if __name__=="__main__":
    a=[float(z) for z in sys.argv[1:]] or [400,16000,140];t0=time.time();print("T,s0,log",a,"certificates used, fraction of plane covered, first failure, weakest total:",cover(*a),"%.0fs"%(time.time()-t0),flush=True)
