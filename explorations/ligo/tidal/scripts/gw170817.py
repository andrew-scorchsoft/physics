"""How well does GW170817 fit stars whose sound speed is capped? Needs the public samples (see README).
usage: python3 gw170817.py folder. Floors come from anchored.floor_one (nuclear matter to rho_m, heaviest star M0).
We use the likelihood of the binary deformability (posterior / prior), not posterior bulk."""
import sys,csv,os,numpy as np
from scipy.stats import gaussian_kde
from anchored import *
D=sys.argv[1]; Z=.0099
lt=lambda m1,m2,l1,l2:16/13*((m1+12*m2)*m1**4*l1+(m2+12*m1)*m2**4*l2)/(m1+m2)**5
def load(f):
    a=np.genfromtxt(f,names=True); return a['m1_detector_frame_Msun']/(1+Z),a['m2_detector_frame_Msun']/(1+Z),a['lambda1'],a['lambda2']
def prior_weight(m1,m2,Lmax=5000.):
    """Density of Lt under flat Lambda_1, Lambda_2, divided by Lt (nearly constant at small Lt), at the posterior masses."""
    r=np.random.default_rng(0); n=60; p=lt(m1.repeat(n),m2.repeat(n),r.uniform(0,Lmax,n*len(m1)),r.uniform(0,Lmax,n*len(m1)))
    e=np.arange(0,2001,100.); h=np.histogram(p,e)[0]/len(p)/100; c=(e[1:]+e[:-1])/2; return lambda L:1/(L*np.interp(L,c,h/c))
X=np.arange(0,1201,5.)
def like(L,w,h=30.):
    k=np.exp(-.5*((X[:,None]-L)/h)**2)@w+np.exp(-.5*((X[:,None]+L)/h)**2)@w; return k/k.max()
CASES=[(1/3,1.,2.),(1/3,1.5,2.),(1/3,1.,1.95),(.4,1.,2.),(.5,1.,2.),(.5,1.5,2.),(.7,1.,2.),(1.,1.,2.)]
M=np.arange(.9,1.96,.15); FL=[np.log([floor_one(m,c[2],c[0],c[1]*RHOS)['L'] for m in M]) for c in CASES]
rows=[]
for name in ('low','high'):
    m1,m2,l1,l2=load(f'{D}/{name}_spin_PhenomPNRT_posterior_samples.dat.gz'); L=lt(m1,m2,l1,l2); w=prior_weight(m1,m2)(L); x=X
    for h in (20.,30.,50.):
        k=like(L,w,h); print(name,'smoothing',h,'peak at',x[k.argmax()],'at 0:',round(k[0],3),'half-max range',x[k>.5][[0,-1]],'at 540:',round(k[108],3))
    k=like(L,w); R=np.random.default_rng(1); B=np.array([like(L[i],w[i]) for i in R.integers(0,len(L),(60,len(L)))])
    for (s,rm,M0),ll in zip(CASES,FL):
        fl=lambda m:np.exp(np.interp(m,M,ll)); sel=(m1<1.95)&(m2>.9); fb=lt(m1[sel],m2[sel],fl(m1[sel]),fl(m2[sel])); q=np.median(fb); lo=np.percentile(fb,5)
        r=k[x>=lo].max(); rb=B[:,x>=lo].max(1)
        rows.append([name,round(s,3),rm,M0,round(float(np.exp(np.interp(1.4,M,ll))),1),round(lo,1),round(q,1),round(r,3),round(np.percentile(rb,5),3),round(np.percentile(rb,95),3)]); print(*rows[-1],flush=True)
with open(os.path.join(os.path.dirname(os.path.abspath(__file__)),'../results/gw170817.csv'),'w') as h:
    w=csv.writer(h); w.writerow('spin_prior s rho_m_over_saturation heaviest_mass floor_Lambda_1p4 floor_binary_5pc floor_binary_median best_relative_likelihood boot5 boot95'.split()); w.writerows(rows)
