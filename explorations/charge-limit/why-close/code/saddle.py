# saddle of q(p0,A0): coarse min over p0 at fixed Q, max over Q, then Newton with C++ q evaluations
import numpy as np,subprocess,sys
from scipy.optimize import fsolve
De=float(sys.argv[1]);lam=float(sys.argv[2]) if len(sys.argv)>2 else 1
def ev(p,a,tol=1e-11):
    o=subprocess.run(['./one',repr(De),repr(lam),repr(float(p)),repr(float(a)),repr(tol)],capture_output=True,text=True).stdout.split()
    return [float(x) for x in o] if o else [np.nan]*4
def grad(x):
    p,a=np.exp(x);h=2e-3
    return [(ev(p*np.exp(h),a)[0]-ev(p*np.exp(-h),a)[0])/(2*h)/De,(ev(p,a*np.exp(h))[0]-ev(p,a*np.exp(-h))[0])/(2*h)/De]
g=np.array([[float(z) for z in l.split()] for l in open('g%g.txt'%De)])
ps=np.unique(g[:,0]);As=np.unique(g[:,1]);q=np.full((len(ps),len(As)),np.nan)
for r in g:q[np.searchsorted(ps,r[0]),np.searchsorted(As,r[1])]=r[2]/De
lp=np.log(ps);la=np.log(As)
gp,ga=np.gradient(q,lp,la);G=np.hypot(gp,ga)
c=[]
for i in range(1,len(ps)-1):
    for j in range(1,len(As)-1):
        w=G[i-1:i+2,j-1:j+2]
        if np.isfinite(w).all() and G[i,j]==w.min() and G[i,j]<.15:c.append((G[i,j],i,j))
seen=[]
for gg,i,j in sorted(c)[:6]:
    x,info,ier,_=fsolve(grad,[lp[i],la[j]],full_output=True,xtol=1e-7)
    r=grad(x)
    if np.hypot(*r)>1e-4 or any(np.hypot(*(x-s))<1e-3 for s in seen):continue
    seen.append(x);h=.01;n_=1
    H=np.array([(np.array(grad(x+h*e))-np.array(grad(x-h*e)))/(2*h) for e in np.eye(2)]);w=np.linalg.eigvalsh((H+H.T)/2)
    p,a=np.exp(x);o=ev(p,a)
    print("Delta=%g p0=%.4f A0=%.4f q/D=%.6f Q=%.5f M=%.5f mu=%.5f K0=%s eig=%s %s"%(De,p,a,o[0]/De,o[1],o[2],o[3],"%.3g"%K(o,p,a) if 0 else '-',np.round(w,3),'SADDLE' if w[0]*w[1]<0 else 'max' if w[0]<0 else 'min'),flush=True)
