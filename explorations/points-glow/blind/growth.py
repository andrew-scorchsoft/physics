"""Free massive field on a sprinkling: second moment of the retarded function from the bottom tip, state-independent.
2D exact theory: E[K^2] has forward-cone transform (1/2)/(s sqrt(s^2+4m^2) - m^4/2) at rho=1 (PROVED in report)."""
from lancz import *; from scipy.special import i0,j0
def run(dim,m2,N,seeds,bins):
    acc=np.zeros((seeds,len(bins)-1)); tip=[]; dg=[]
    for s in range(seeds):
        r=np.random.default_rng([77,dim,N,s]); X,T=diamond(dim,N,r); X=np.vstack([[-T/2]+[0]*(dim-1),X])
        if dim==2: X=X[np.argsort(X[:,0]+X[:,1],kind="stable")]; 
        o=np.argmin(X[:,0]); 
        if dim==2 and o!=0: raise SystemExit("tip")
        op=Sk(X,dim,m2,1); e=np.zeros(len(X)); e[o]=1; k=op.K(e); d=X-X[o]; tau=np.sqrt(np.clip(d[:,0]**2-(d[:,1:]**2).sum(1),0,None))
        idx=np.digitize(tau,bins)-1
        for b in range(len(bins)-1): acc[s,b]=(k[idx==b]**2).mean() if (idx==b).any() else np.nan
    return acc,T
if __name__=="__main__":
    for m2,N,sd in ((1.,800,400),(.5,3000,200),(.25,8000,100)):
        T=np.sqrt(2*N); bins=np.linspace(0.05,.95,10)*T; a,T=run(2,m2,N,sd,bins); c=(bins[1:]+bins[:-1])/2
        m=np.sqrt(m2); s=np.sqrt(-2*m2+np.sqrt(4*m2**2+m2**4/4)); h=(2*s*s+4*m2)/np.sqrt(s*s+4*m2); amp=s/(2*h)
        print("2D m2",m2,"s*",s,"m^3/4",m**3/4)
        for b in range(len(c)): 
            x=a[:,b]; print("  tau %.1f  <K^2> %.4g +- %.2g  theory(asympt) %.4g  continuum %.3g  typical exp<log> %.3g"%(c[b],np.nanmean(x),np.nanstd(x)/sd**.5,amp*np.trapezoid(i0(s*np.linspace(bins[b],bins[b+1],50))*np.linspace(bins[b],bins[b+1],50)**1,np.linspace(bins[b],bins[b+1],50))/((bins[b+1]**2-bins[b]**2)/2),np.mean(j0(m*np.linspace(bins[b],bins[b+1],200))**2)/4,np.exp(np.nanmean(np.log(x)))))
