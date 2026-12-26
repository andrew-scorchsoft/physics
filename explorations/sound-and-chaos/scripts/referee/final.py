import sys;from search import *
import search
n,a,key,it=int(sys.argv[1]),float(sys.argv[2]),sys.argv[3],int(sys.argv[4])
bd=[(-1,3.5)]+[(-2.,2.5)]*(nk-1)+[(-4,.7)]*nk+[(-12,3)]*nk
bnd=-2/(1-a) if a<1 else -np.inf
best=9
for seed in (1,2):
    search.BEST[0]=9.
    r=DE(obj,bd,args=(n,a,key),maxiter=it,popsize=4,seed=seed,tol=1e-9,x0=np.r_[1.5,np.zeros(nk-1),[-3,-1,.4,.4,.4,-2,-3],[0,0,0,-6,-12,-12,-12]],polish=False,mutation=(.3,.9),recombination=.8)
    o=[]
    for N in (3000,12000,30000):
        z=analyse(*state(r.x,n,a,N),a,n); o.append((z['neg'],round(np.log(z['ratio'])/a,4),round(z['F'],4),round(z['det'],4)))
    print(n,a,key,'seed',seed,'min %.4f'%r.fun,o,'| A %.4f chi-step %.4f det-step %.4f RN %.4f'%(bnd,-2/(n-a),-2/(n*(1+a)),-np.log(1+(n+1)*a/(2*n))/a),flush=True)
    np.save(f'fin_{n}_{a}_{key}_{seed}.npy',r.x)
