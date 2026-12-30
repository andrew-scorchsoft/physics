"""Exact angular-radial FI diagnostic, read-only original samples."""
import math
import numpy as np
from pathlib import Path
from scipy.special import hyp1f1, roots_genlaguerre, roots_legendre, poch, eval_jacobi, betaln, gammaln
import sys
root=Path(sys.argv[1] if len(sys.argv)>1 else Path(__file__).resolve().parents[4])
folder=root/'papers/gravity/gravity-49/reviews/audit-v4'
hvals=[2,4,6,8,12,16]
r,lw=roots_genlaguerre(128,19); lw/=math.factorial(19)
th,tw=roots_legendre(96); tw*=.5
worst=0.
for h in [2,4,6,8,12]:
    z=h*h/32
    for q in [0,.05,.5,1]:
        f=np.exp(-z)*hyp1f1(20,1.5,z*q)
        b=np.sqrt(4*z*q*r)
        g=(np.exp(b[:,None]*th[None,:]-z)@tw)@lw
        worst=max(worst,abs(f-g)/max(abs(f),1e-300))
print('hypergeometric independent quadrature worst relative discrepancy',worst)
assert worst<1e-10
samples=[]
for p in sorted(folder.glob('mc*.npz')):
    d=np.load(p)
    # no phase assumption except recorded imaginary residual
    w=d['weights']; S=d['sb']; t2=np.sqrt(3840*d['h4'])
    Q=t2/(32*S)
    assert np.isfinite(Q).all() and np.min(Q)>=-1e-10 and np.max(Q)<=1+1e-10
    samples.append((p.stem,w,Q,S,t2))
print('sample count',sum(len(t[1]) for t in samples), 'Q limits',min(t[2].min() for t in samples),max(t[2].max() for t in samples))
print('max imaginary weight',max(abs(t[1].imag).max() for t in samples))

def series_for(sample):
    _,w,Q,S,t2=sample
    vals={}
    for h in hvals:
        z=h*h/32
        # directional average exp(-z) sinh(h*sqrt(t2)/16)/(h*sqrt(t2)/16)
        a=h*np.sqrt(t2)/16
        direct=np.exp(-z+np.log(np.sinh(a)/a))
        averaged=np.exp(-z)*hyp1f1(20,1.5,z*Q)
        vals[f'raw h={h:2d}']=direct
        vals[f'RB  h={h:2d}']=averaged
    for n in range(1,7):
        m=poch(1.5,n)/poch(20.,n)
        vals[f'moment n={n} / beta']=Q**n/m
    # Jacobi orthogonal on (0,1) with weight x^(a-1)(1-x)^(b-1)
    a,b=1.5,18.5
    for n in range(1,5):
        norm=np.exp(gammaln(n+b)+gammaln(n+a)-np.log(2*n+a+b-1)-gammaln(n+1)-gammaln(n+a+b-1)-betaln(a,b))
        vals[f'Jacobi n={n}']=eval_jacobi(n,b-1,a-1,2*Q-1)/np.sqrt(norm)
    return vals
values=[series_for(t) for t in samples]
def stats(index,label):
    weights=[samples[i][1] for i in index]
    w=np.concatenate(weights).real
    print('\n',label,'paths',len(w),'seed count',len(weights),'signed mass',w.sum()/abs(w).sum(), 'mean',w.mean())
    print('observable\tE\tpath_se\tseed_jack_se\tabsESS\tmax seed ratio')
    for key in values[index[0]]:
        o=np.concatenate([values[i][key] for i in index]); y=w*o; ratio=y.sum()/w.sum()
        path_se=np.std(y-ratio*w,ddof=1)*np.sqrt(len(w))/abs(w.sum())
        ys=np.array([(samples[i][1].real*values[i][key]).sum() for i in index]); ws=np.array([samples[i][1].real.sum() for i in index])
        j=(ys.sum()-ys)/(ws.sum()-ws)
        se=np.sqrt((len(j)-1)/len(j)*sum((j-j.mean())**2))
        raw_ess=abs(y).sum()**2/(abs(y)**2).sum()
        print(f'{key}\t{ratio:.9g}\t{path_se:.5g}\t{se:.5g}\t{raw_ess:.5g}\t{(ys/ws).min():.5g}..{(ys/ws).max():.5g}')
stats(list(range(6)),'Gaussian proposal seeds 621..626')
stats(list(range(6,12)),'Student proposal seeds 641..646')
stats(list(range(12)),'Pooled (two proposal families, unequal seed sizes)')
