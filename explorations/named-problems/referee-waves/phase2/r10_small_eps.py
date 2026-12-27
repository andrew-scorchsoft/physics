"""homogeneous start, T=19 (one sprinkling of 1.4e5 elements): variance of count operator over exact volume-only variance, and slopes"""
import sys; sys.path.insert(0,"../phase1")
import numpy as np
from r6_homog import S as Sth
a=np.fromfile(sys.argv[1]); N,no=int(a[0]),int(a[1]); T=a[2]; p=a[3:3+4*N].reshape(N,4); ph=a[3+4*N:].reshape(N,no)
print("N",N)
for i,e in ((0,.03),(1,.01)):
    lk=e**-.25; t,s=Sth(e,T/lk); print("eps",e)
    for lo in np.arange(0,18,1.5):
        k=(p[:,0]>=lo)&(p[:,0]<lo+1.5)
        if k.sum()<100: continue
        c=ph[k,2*i]; v=ph[k,2*i+1]; th=np.interp(p[k,0]/lk,t,s).mean()-1
        print("  t/lk %.2f  n %6d  count mean %.3f var %.4g  median|dev|/rms %.2f | volume var %.4g exact %.4g | ratio %.2f"%((lo+.75)/lk,k.sum(),c.mean(),np.mean((c-1)**2),np.median(abs(c-1))/np.sqrt(np.mean((c-1)**2)),np.mean((v-1)**2),th,np.mean((c-1)**2)/th))
