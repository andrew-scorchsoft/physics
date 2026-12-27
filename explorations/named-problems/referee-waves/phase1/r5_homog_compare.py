"""homogeneous start (mean solution = 1 exactly). Compare count operator, volume model, exact volume theory; also coarse-grained field."""
import numpy as np, glob, sys
from r6_homog import S as Sth
D=sys.argv[1]; pat=sys.argv[2]
def load(f):
    a=np.fromfile(f); N,no=int(a[0]),int(a[1]); return a[2],a[3:3+4*N].reshape(N,4), a[3+4*N:].reshape(N,no)
fs=sorted(glob.glob(D+"/"+pat)); L=[load(f) for f in fs]; T=L[0][0]; print(len(fs),"sprinklings, T=",T,"N~",len(L[0][1]))
edges=np.arange(0,T,1.4)
for i,eps in enumerate((1,.3,.1,.03)):
    lk=eps**-.25; t,s=Sth(eps,T/lk)
    print("eps",eps,"\n   t     n    count: mean   Var     median|phi|  rms | volume: mean  Var   | exact volume Var | ratio count/exact-vol var")
    for lo in edges:
        c=[];v=[];th=[]
        for _,p,ph in L:
            k=(p[:,0]>=lo)&(p[:,0]<lo+1.4); c.append(ph[k,i]); v.append(ph[k,4+i]); th.append(np.interp(p[k,0]/lk,t,s))
        c=np.concatenate(c); v=np.concatenate(v); th=np.concatenate(th)
        if len(c)<60: continue
        print("  %5.2f %6d | %9.3g %9.3g %9.3g %9.3g | %9.3g %9.3g | %9.3g | %6.2f"%(lo+.7,len(c),c.mean(),np.mean((c-1)**2),np.median(abs(c)),np.sqrt(np.mean(c**2)),v.mean(),np.mean((v-1)**2),th.mean()-1,np.mean((c-1)**2)/(th.mean()-1)))
