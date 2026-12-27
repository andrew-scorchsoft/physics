# smallest fluid strength at which the branch from the vacuum rises in a without folding back
from arc import *
def fold(h,B):
    o=trace(h,B,verb=False,amax=2.,tmax=25,n=600); o=[r for r in o if r]; a=np.array([r['a'] for r in o])
    for i in range(1,len(a)-1):
        if a[i]>a[i-1]+1e-9 and a[i+1]<a[i]-1e-9: return o[i],o[-1],True
    return o[int(a.argmax())],o[-1],False
for h in map(float,sys.argv[1].split(',')):
    lo,hi=None,None; B=float(sys.argv[2])
    while lo is None or hi is None or hi/lo>1.02:
        m,e,f=fold(h,B); print('h %g B %.5g fold %s a %.4f b0 %.4f K0 %.4g xedge %.2f | last a %.4f K0 %.4g'%(h,B,f,m['a'],m['b0'],m['K0'],m['xedge'],e['a'],e['K0']),flush=True)
        if f: lo=B
        else: hi=B
        B=(lo*2 if hi is None else hi/2 if lo is None else (lo*hi)**.5)
        if B>3e5: print('fold at every B tried'); break
        if B<1e-3: break
    print('## h=%g q/m=%.3f Bf in (%s, %s)'%(h,1/h if h else np.inf,lo,hi),flush=True)
