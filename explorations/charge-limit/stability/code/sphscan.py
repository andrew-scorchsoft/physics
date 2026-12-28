from sph import *
from scipy.optimize import brentq
from scipy.interpolate import CubicSpline as CS
def scan(De,rq,ps,N=70,L=1.):
    s=Sph(N,De,De*rq,L); u=seed(s,ps[0]); us=[];R=[];cx=0
    for i,p0 in enumerate(ps):
        g=u if len(us)<3 else us[-3]-3*us[-2]+3*us[-1]
        un,st=s.bg(p0,g)
        if st>1e-6 or not np.isfinite(st): print('  stopped at',p0,st); break
        us.append(un);u=un; Q,M=s.QM(un); ev=s.modes(un); lo=ev[np.abs(ev)<60]; cx=max(cx,(np.abs(lo.imag)/(np.abs(lo)+1)).max()); R.append((p0,un[-1],Q,M,ev[0].real,ev[1].real))
    R=np.array(R); p=R[:,0]; out=[]
    for k,nm in ((1,'mu'),(2,'Q'),(3,'M')):
        d=CS(p,R[:,k]).derivative(); out.append((nm,[round(float(x),5) for x in d.roots(extrapolate=False) if x>p[0]+.002]))
    for k in (4,5): out.append(('G2_%d=0'%(k-3),[round(float(x),5) for x in CS(p,R[:,k]).roots(extrapolate=False)]))
    print('De %g q/qW %g N %d range to %.3f'%(De,rq,N,p[-1]),out,'max |Im|/|G2| of low modes %.1e'%cx,'max G2 %.3g'%R[:,4].max(),flush=True); return R
if __name__=='__main__':
    for De,rq,pm in ((2,1.,1.6),(2,.97,1.6),(2,.8,1.4),(4,1.,1.),(8,1.,.75),(8,.95,.75),(8,1.02,.75),(8,1.1,.75)):
        for N,L in ((60,.7),(90,.5)):
            try: R=scan(De,rq,np.arange(.01,pm,.01),N,L)
            except Exception as e: print('exc',De,rq,N,e)
