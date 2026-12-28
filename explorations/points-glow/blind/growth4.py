"""4D massive links: mean square of K_R from bottom tip vs proper time, all points not linked to the tip and all."""
from growth import *; from scipy.special import j1
N,sd=60000,8; T=(24*N/np.pi)**.25; bins=np.array([3,5,7,9,11,13,15,17,19,21,23,25.]); c=(bins[1:]+bins[:-1])/2
ms=[.25,1.,2.,4.]; A={m:np.zeros((sd,len(c))) for m in ms}
for s in range(sd):
    r=np.random.default_rng([78,N,s]); X,T=diamond(4,N,r); X=np.vstack([[-T/2,0,0,0],X]); op=Sk(X,4,0.,1); e=np.zeros(len(X)); e[0]=1
    d=X-X[0]; tau=np.sqrt(np.clip(d[:,0]**2-(d[:,1:]**2).sum(1),0,None)); idx=np.digitize(tau,bins)-1
    for m in ms:
        op.m2=m; k=op.K(e)
        for b in range(len(c)): A[m][s,b]=(k[idx==b]**2).mean()
for m in ms:
    print("4D m2",m,"predicted s* (path-pair, no overlaps) %.3f"%(0.2143*m)); y=A[m].mean(0); M=np.sqrt(m)
    for b in range(len(c)): print("  tau %.0f <K^2> %.3g +- %.1g  continuum %.2g"%(c[b],y[b],A[m][:,b].std(ddof=1)/sd**.5,(M*j1(M*c[b])/(4*np.pi*c[b]))**2))
    yy=np.log(y*c**1.5) # I1-like ~ e^{s tau}/tau^{3/2}
    print("  fitted growth of <K^2> (last 6 bins): pure exp %.3f, exp*tau^-1.5 %.3f"%(np.polyfit(c[-6:],np.log(y[-6:]),1)[0],np.polyfit(c[-6:],yy[-6:],1)[0]))
