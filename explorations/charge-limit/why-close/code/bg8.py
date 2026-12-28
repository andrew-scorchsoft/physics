from onset import *;import sys
n=float(sys.argv[1]);As=[float(x) for x in sys.argv[4:]];gr=Grid(int(sys.argv[2]),int(sys.argv[3]));wk=Weak(gr,80,24);np.seterr(all='ignore')
u=start(gr);old=None
for a in As:
    g=u if old is None else u+(u-old[1])*(a-pa)/(pa-old[0])
    un,ok=solve(gr,lambda r:a*(1+r*r)**(-n/2),g)
    if not ok:print('fail',a,flush=True);break
    if old is None and a==As[0]:old=None if a!=As[0] else None
    if 'pa' in globals():old=(pa,u)
    pa=a;u=un
    p,h1,h2,G,z=hess(gr,u);D=[2,4,5,6,7]
    print('n=%g a=%.4f P=%.6f z=%.4f g=%.3f trace %.4f id %.4f h=%.3f,%.3f | q_on P/D '%(n,a,p,z,G,h1+2*h2,3-(1-p*p)*G*G,h1,h2)+' '.join('%g:%.5f'%(d,onset(gr,u,d,wk)*p/d) for d in D),flush=True)
