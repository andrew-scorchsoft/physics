"""Do the tidal posteriors of the other light events say anything beyond their priors? usage: python3 -I events.py folder (needs h5py)."""
import h5py,sys,numpy as np
D=sys.argv[1]
def pr(g,n):
    for a in ('samples',):
        p=g['priors'][a]
        if isinstance(p,h5py.Dataset) and n in (p.dtype.names or ()): return p[n]
        if isinstance(p,h5py.Group):
            if n in p: return p[n][()]
    return None
for f,keep in (('g425.h5',None),('g529.h5',None)):
    h=h5py.File(f'{D}/{f}')
    for k in h:
        if 'posterior_samples' not in h[k]: continue
        q=h[k]['posterior_samples']; n=[x for x in q.dtype.names if x in('lambda_1','lambda_2','lambda_tilde')]
        for x in n:
            v=q[x]; p=pr(h[k],x) if 'priors' in h[k] else None; e=np.linspace(0,5000 if x!='lambda_tilde' else 3000,11)
            print(f,k,x,'post pct 5/50/95',np.percentile(v,[5,50,95]).round(0),'max',v.max().round(0)); 
            print('   post',(np.histogram(v,e)[0]/len(v)).round(3)); 
            if p is not None: print('   prior',(np.histogram(p,e)[0]/len(p)).round(3))
        if n: print('   masses',np.percentile(q['mass_1_source'],[5,50,95]).round(2),np.percentile(q['mass_2_source'],[5,50,95]).round(2),'P(m1<2.5)',np.mean(q['mass_1_source']<2.5).round(3))
