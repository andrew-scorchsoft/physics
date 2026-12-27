"""How much of each public mass-radius posterior lies past the proof lines. usage: samples.py J0740_equal_weights J0437_equal_weights huang_joint.csv.gz huang_xray.csv.gz"""
import sys,numpy as np
K=1.476625; D={}
def two(f):
    a=np.loadtxt(f); m,r=a[:,0],a[:,1]
    if np.median(m)>np.median(r): m,r=r,m
    return m,r,np.ones(len(m))
D['J0740 Salmi+24']=two(sys.argv[1]); D['J0437 Stammler+26']=two(sys.argv[2])
for n,f in (('J0740 Huang26 with radio',sys.argv[3]),('J0740 Huang26 X-ray only',sys.argv[4])):
    a=np.genfromtxt(f,delimiter=',',names=True); D[n]=(a['mass_msun'],a['radius_km'],a['weight'])
for n,(m,r,w) in D.items():
    C=K*m/r; i=np.argsort(C); c=np.cumsum(w[i])/w.sum(); q=[C[i][np.searchsorted(c,x)] for x in (.0013,.16,.5,.84,.9987)]
    print('%-26s n_eff %7d  M %.3f R %.2f  C 0.13/16/50/84/99.87%%: %s  P(C>0.2432) %.3f P(C>0.2707) %.4f P(C>0.3126) %.6f'%(n,w.sum()**2/(w**2).sum(),np.average(m,weights=w),np.average(r,weights=w),np.round(q,4),*(w[C>x].sum()/w.sum() for x in (.2432,.270734,.312583))))
