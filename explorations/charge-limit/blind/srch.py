# search for disconnected hairy solutions at given (De,q,a) from many starting guesses; and BKT-type fits of q(delta) at fixed a
from qca import *
import sys
rng=np.random.default_rng(1)
def search(De,q,a,seeds,N=60,kap=3,n=60):
    s=P(N,De,kap); G=[]
    for q0,dm in seeds:
        o=deep(s,q0,dm,log=False,ret=True); G+= [x['X'] for x in o[::4]]
    found=[]
    for t in range(n):
        X=G[rng.integers(len(G))].copy(); m=s.n
        X[4*m:]*=np.exp(rng.normal(0,.7)); X[3*m:4*m]*=np.exp(rng.normal(0,.3)); X[:m]+=rng.normal(0,1)*s.z**2; 
        if rng.random()<.3: X[4*m:]*=np.cos(rng.uniform(1,6)*s.z)
        r=s.newton(X,q,a,itmax=60)
        if r is None: continue
        d=s.diag(r[0],q)
        if d['zz']>1e-4: continue
        found.append((round(abs(d['phi0']),4),round(d['ab'],3)))
    from collections import Counter
    print('search De',De,'q/qW %.4f'%(q/De),'a',a,'starts',n,'converged:',dict(Counter(found)),flush=True)
def bkt(De,q0,a,N,kap,dm):
    o=fixa(P(N,De,kap),q0,a,dm); d=-np.array([x[0] for x in o]); q=np.array([x[1] for x in o]); from scipy.optimize import curve_fit
    k=d>d[-1]*.55; f=lambda x,qi,c,x0: qi+c/(x+x0)**2
    p,_=curve_fit(f,d[k],q[k],p0=[q[-1]*.97,50,3],maxfev=20000); qb=np.sqrt(2*De*(De-3)+3)
    print('fit De',De,'a',a,'range delta to -%.1f'%d[-1],'q_inf/qW %.4f'%(p[0]/De),'planar RN threshold/qW %.4f'%(qb/De),flush=True)
if __name__=='__main__':
    search(6,6.0,1.1,[(6.0,10),(6.6,8)]); search(6,6.0,1.5,[(6.0,14),(6.6,10),(7.2,8)]); search(6,6.0,2.5,[(6.0,14),(6.6,10),(7.2,8)])
    search(8,8.0,1.3,[(8.0,14),(9.4,10)]); search(8,8.0,2.,[(8.0,14),(9.4,10)])
    for z in ((4,4.4,2.,90,4,24),(4,4.4,3.,90,4,24),(6,6.9,2.,90,4,21),(6,6.9,3.,90,4,21),(8,9.8,1.5,90,4,20),(8,9.8,2.,90,4,20)):
        try: bkt(*z)
        except Exception as e: print(z,'err',e)
