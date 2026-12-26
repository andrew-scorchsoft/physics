from search import *
def trial(b,a):
    f,x=b['f'],b['x'];n=b['n'];k=n-1
    tau=np.where(x<.5,-np.log1p(-np.minimum(x,.5)),-np.log(np.maximum(f,1e-300)));t1=2*a/(1-a)
    et=np.where(tau<=t1,1-(1-a)*tau/2,(1-a)*np.exp(-np.maximum(tau-t1,0)/2)); et[-1]=0
    u,c,D=b['u'],b['c'],b['D'];w=D/c
    # E/(nC_h) = kH + int [ck (eta^2)' + g c (eta^2)' + 2uc eta'^2] dtau  (exact cell increments of eta)
    m=lambda y:.5*(y[1:]+y[:-1]); de=np.diff(et);dt=np.diff(tau); dt[-1]=max(dt[-1],1e-300)
    s=np.where(np.isfinite(dt)&(dt>0),de**2/np.maximum(dt,1e-300),0)
    return k*b['H']+np.sum(m(c*(k+u)+D)*np.diff(et**2))+np.sum(2*m(u*c)*s)
for key,seed in (('neg',1),('neg',2),('F',1)):
    p=np.load(f'opt_2_0.2_{key}_{seed}.npy')
    for N in (700,1500,3000,6000,12000,40000):
        z=analyse(*state(p,2,.2,N),.2,2);b=z['b']
        print(key,seed,N,len(b['l']),z['neg'],'%.4f'%(np.log(z['ratio'])/.2),'E[trial]=%.4f'%trial(b,.2),'max|dlogR|cell %.2g'%np.abs(np.diff(np.log(b['R']))).max(),'max du %.2g dlogK %.2g'%(np.abs(np.diff(b['u'])).max(),np.abs(np.diff(b['logK'])).max()), 'max dx %.2g'%np.diff(b['x']).max(),'|x+f-1| %.1e'%abs(b['x']+b['f']-1).max())
