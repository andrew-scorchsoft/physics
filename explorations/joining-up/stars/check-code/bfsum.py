"""Splits the Bayes factor for a negative trace anomaly into what each kind of data adds. usage: bfsum.py lik.npz bf.txt log|uni (reads the rows bayes.py kept)"""
import sys,json,numpy as np
import fit
from fit import SETS
S={'BW':(['BW'],[0,1]),'BW+J0952':(['BW'],[0,1,2]),'M':(['M'],[3]),'A':(['A'],[3]),'A+R':(['A+R'],[])}
names=sorted({x for v in S.values() for x in SETS[v[0][0]]}); nn=len(names); pr=sys.argv[3]
J=[json.loads(l) for l in open(sys.argv[2])]; J=[j for j in J if j['prior']==pr]; R=[np.load(sys.argv[1].replace('lik.npz','bf_%s_%d.npy'%(pr,j['seed']))) for j in J]; r=np.concatenate(R)
p0,p1=sum(j['prior_pos'] for j in J),sum(j['prior_neg'] for j in J); neg=r[:,0]>0; print(pr,'draws with a star: never negative',p0,' negative somewhere',p1,'| share of each side whose heaviest star beats 2 Msun: %.3f %.3f'%((r[~neg,1]>2).sum()/p0,(r[neg,1]>2).sum()/p1))
def bf(L):
    a,b=L[neg].sum()/p1,L[~neg].sum()/p0; e=np.sqrt((L[neg]**2).sum()/L[neg].sum()**2+(L[~neg]**2).sum()/L[~neg].sum()**2); return '%.2f +/- %.0f%%'%(a/b,100*e)
o=3+nn+1+4
for k,(s,ms) in S.items():
    i=[3+names.index(x) for x in SETS[s[0]]]; m=r[:,[3+nn+1+j for j in ms]].prod(1); X=r[:,i].prod(1); g=r[:,3+nn]
    c=r[:,[o+names.index(x) for x in SETS[s[0]]]].sum(1)+r[:,o+nn]+r[:,[o+nn+1+j for j in ms]].sum(1)
    print('%-9s all %s | masses only %s | radii only %s | tides only %s | best fit: negative %.2f, never negative %.2f'%(k,bf(m*X*g),bf(m) if ms else '-',bf(X),bf(g),c[neg].min(),c[~neg].min()))
