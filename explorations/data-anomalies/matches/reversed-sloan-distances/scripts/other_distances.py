# Usage: python3 -I other_distances.py DATA_DIR
# independent internal check: in the same groups, do Sloan FP distances and supernova / Tully-Fisher / SBF distances agree on which side of the Hubble line they fall?
import numpy as np, sys, re
from collections import defaultdict
D=sys.argv[1]
def tsv(f):
    L=[l.rstrip('\n').split('\t') for l in open(f) if l.strip() and l[0]!='#']; h=L[0]
    n=lambda s: float(s) if re.match(r'^\s*[-+]?[\d.]+\s*$',s) else np.nan
    A=np.array([[n(x) for x in r] for r in L[3:] if len(r)==len(h)]); return {k:A[:,i] for i,k in enumerate(h)}
cf=tsv(D+'/other/cf4.tsv')
f=open(D+'/howlett/SDSS_PV_public.dat'); h=f.readline().strip('# \n').split()
S=np.array([[float(x) if re.match(r'^[-+\d.eE]+$',x) else np.nan for x in l.split()] for l in f if l[0]!='#']); pv={k:S[:,i] for i,k in enumerate(h)}
i={int(p):k for k,p in enumerate(pv['PGC']) if p==p}
mu=lambda cz:5*np.log10(cz/75*(1+.775*cz/299792.458))+25
G=defaultdict(list)
for a in range(len(cf['PGC'])): G[cf['1PGC'][a]].append(a)
rng=np.random.default_rng(1)
def run(col,sloan=True,galaxy=False):
    X,Y,W,SX=[],[],[],[]
    for g,m in G.items():
        for sub in ([[k] for k in m] if galaxy else [m]):
            fp=[k for k in sub if np.isfinite(cf['DMfp'][k]) and ((int(cf['PGC'][k]) in i)==sloan)]
            ot=[k for k in sub if np.isfinite(cf[col][k])]
            if not fp or not ot: continue
            cz=np.nanmean(cf['Vcmb'][m]); 
            if not cz>1500: continue
            m0=mu(cz); wf=1/cf['e_DMfp'][fp]**2; wo=1/cf['e_'+col][ot]**2
            X.append((wf*(cf['DMfp'][fp]-m0)).sum()/wf.sum()); Y.append((wo*(cf[col][ot]-m0)).sum()/wo.sum()); W.append((1/wf.sum(),1/wo.sum()))
            SX.append(np.mean([pv['logdist_corr'][i[int(cf['PGC'][k])]] for k in fp]) if sloan else np.nan)
    X,Y,W,SX=map(np.array,(X,Y,W,SX)); k=(abs(X)<2)&(abs(Y)<2); X,Y,W,SX=X[k],Y[k],W[k],SX[k]
    if len(X)<8: print(col,sloan,len(X)); return
    r=np.corrcoef(X,Y)[0,1]; bs=[]; 
    for _ in range(4000):
        q=rng.integers(0,len(X),len(X)); bs.append(np.corrcoef(X[q],Y[q])[0,1])
    a=X-X.mean(); b=Y-Y.mean(); c=(a*b).mean()
    # direct contest: scatter of (other - listed) against (other - flipped), errors identical either way
    u=(b-a); v=(b+a)
    print(f'{col:7s} {"Sloan" if sloan else "other FP"} {"same galaxy" if galaxy else "same group"} n={len(X)} corr={r:+.3f} +- {np.std(bs):.3f}  rms(other-listed)={u.std():.3f} rms(other-flipped)={v.std():.3f}  cov={c:+.4f}', 'corr with source ratio %.3f'%np.corrcoef(SX,Y)[0,1] if sloan else '')
for gal in (True,False):
    for col in ('DMsnIa','DMtf','DMsbf'):
        for s in (True,False): run(col,s,gal)
