"""Bayes factor for a negative trace anomaly, in the style of Brandes & Weise (sound speed squared piecewise linear in energy density, six segments; likelihood integrated
over each star's mass with their flat mass prior up to Mmax), next to the ratio of best fits, for four priors on the same matter.
Not their code or their exact inputs: chiral band to 1.1 n0 as a hard limit, no perturbative QCD, no GW190425. usage: bayes.py lik.npz n_samples seed prior"""
import sys,json,numpy as np
import fit
from fit import *
def draw(rng,prior,cap=1.):
    a=rng.random(); P,E=nuclear(a,1.1); e0=E[-1]; c0=(P[-1]-P[-2])/(E[-1]-E[-2]); n=6
    ek=np.sort(np.exp(rng.uniform(np.log(e0),np.log(4000.),n))); 
    if prior.startswith('log'): ck=np.exp(rng.uniform(np.log(.01),0,n))       # log-uniform sound speed squared
    else: ck=rng.random(n)                                                      # uniform
    ek=np.r_[e0,ek]; ck=np.r_[c0,ck]; ed=np.unique(np.concatenate([np.exp(np.linspace(np.log(ek[i]),np.log(ek[i+1]),7)) for i in range(n)])); mid=.5*(ed[1:]+ed[:-1]); c=np.interp(mid,ek,ck)
    p=P[-1]+np.cumsum(c*np.diff(ed)); return np.r_[P,p],np.r_[E,ed[1:]],np.r_[np.diff(P)/np.diff(E),c,ck[-1]]
if __name__=='__main__':
    T=fit.T; n,seed,prior=int(sys.argv[2]),int(sys.argv[3]),sys.argv[4]; rng=np.random.default_rng(seed); W=[];t0=0; F={'BW':(SETS['BW'],[(1.908,.016),(2.01,.04)]),'BW+J0952':(SETS['BW'],[(1.908,.016),(2.01,.04),(2.30,.2)]),'M':(SETS['M'],[(1.937,.014)]),'A':(SETS['A'],[(1.937,.014)]),'A+R':(SETS['A+R'],[])}
    allnames=sorted({x for v in F.values() for x in v[0]}); masses=[(1.908,.016),(2.01,.04),(2.30,.2),(1.937,.014)]
    from math import erf,sqrt
    rows=[]; N=[0,0]
    for k in range(n):
        P,E,C=draw(rng,prior); seg=stable(P,E,C,npc=30)
        if not seg: continue
        mm=max(s[0].max() for s in seg)
        pm=max(s[3][-1] for s in seg); pp=np.geomspace(P[1],pm,400); ee=np.interp(pp,P,E); neg=bool((pp/ee).max()>1/3); N[neg]+=1
        if mm<1.85: continue
        o=dense(seg); a=np.concatenate(o)
        pr=1/(mm-.5); lm=[]
        for nm in allnames:
            v=0.
            for s in o:
                x=.5*(s[1:]+s[:-1]); dM=np.abs(np.diff(s[:,0])); v+=(np.exp(-.5*map_coordinates(T[nm],[(x[:,0]-.9)/.01,(x[:,1]-6)/.05],order=1,mode='nearest'))*dM).sum()
            lm.append(v*pr)
        t=terms(seg,[],'low',None)[0]; g=np.exp(-.5*t[0])*pr**2; mss=[.5*(1+erf((mm-m)/sqrt(2)/s))*pr for m,s in masses]
        tp=terms(seg,allnames,'low',None)[0]; pmss=[(min(mm-m,0)/s)**2 for m,s in masses]
        rows.append([neg,mm,(pp/ee).max()]+lm+[g]+mss+list(tp)+pmss)
    r=np.array(rows); nn=len(allnames); neg=r[:,0]>0; out=dict(prior=prior,n=n,seed=seed,kept=len(r))
    for f,(nm,ms) in F.items():
        i=[3+allnames.index(x) for x in nm]; j=[3+nn+1+masses.index(m) for m in ms]; L=r[:,i].prod(1)*r[:,3+nn]*(r[:,j].prod(1) if j else 1)
        o=3+nn+1+4; c2=r[:,[o+allnames.index(x) for x in nm]].sum(1)+r[:,o+nn]+(r[:,[o+nn+1+masses.index(m) for m in ms]].sum(1) if ms else 0)
        out[f]=dict(L=[L[neg].sum(),(L[neg]**2).sum(),L[~neg].sum(),(L[~neg]**2).sum()],best=[c2[neg].min(),c2[~neg].min()])
    out['prior_pos'],out['prior_neg']=N; out['n_neg_kept']=int(neg.sum()); out['n_pos_kept']=int((~neg).sum()); 
    np.save(sys.argv[1].replace('lik.npz','bf_%s_%d.npy'%(prior,seed)),r); print(json.dumps(out))
