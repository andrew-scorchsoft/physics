"""Do any inside/outside verdicts survive every gamma from 0.5 to 0.99 and both tests? Reads results/scalar_limits.csv.
Coupling held fixed at the published limit. omega_c = frequency where the advance first fails the test.
Tests: advance < 1/omega (kappa=1); advance < 1/(packet width), width (1-gamma)/2 (kappa=2/(1-gamma)).
Definition of delay: fixed mixture or eigenchannel. 'reflected' keeps only gammas where at omega_c the barrier lets
under 1 per cent through: exp(-pi(1-gamma)(l+1/2)) < 0.01, and l >= 2.
"""
import csv, os
from gamma_scan import *
G=np.r_[np.arange(.5,.96,.05),.97,.98,.99]; K=[consts(g) for g in G]
def om(C,g,a,k,eig):
    if not eig: return k/(C*a)
    f=lambda s: eigen_adv(C*a*np.exp(s),g/np.exp(s))-k
    return np.exp(brentq(f,np.log(1e-4),np.log(1e8)))
def verdict(lo,hi): return 'inside' if lo>2 else 'outside' if hi<.5 else 'undecided'
rows=[]
for r in csv.DictReader(open(os.path.join(OUT,'scalar_limits.csv'))):
    a=float(r['alpha']); wu=float(r['omega_used_GM']); al=[]; rf=[]
    for gam,(C,g,_) in zip(G,K):
        for k in (1,2/(1-gam)):
            for e in (0,1):
                w=om(C,g,a,k,e); al.append(w/wu); L=(27/gam)**.5*w
                if np.pi*(1-gam)*L>np.log(100) and L>=2.5: rf.append(w/wu)
    # stricter reading: waves must be allowed all the way up to Lambda = 1/(GM sqrt(alpha)); value = alpha_max/alpha
    st=[(k/C)**2/a for gam,(C,g,_) in zip(G,K) for k in (1,2/(1-gam))]
    rows.append((r['event'],r['theory'],r['phase'],a,'%.2g'%min(al),'%.2g'%max(al),verdict(min(al),max(al)),
      '%.2g'%min(rf) if rf else '-','%.2g'%max(rf) if rf else '-',verdict(min(rf),max(rf)) if rf else 'undecided','%.2g'%min(st),'%.2g'%max(st),
      'inside' if min(st)>1 else 'outside' if max(st)<1 else 'undecided'))
h='event theory phase alpha ratio_min_all_gamma ratio_max_all_gamma verdict_all_gamma ratio_min_reflected ratio_max_reflected verdict_reflected alphamax_over_alpha_min alphamax_over_alpha_max verdict_waves_up_to_Lambda'.split()
with open(os.path.join(OUT,'event_verdicts.csv'),'w',newline='') as f: w=csv.writer(f); w.writerow(h); w.writerows(rows)
for r in rows: print(*r,sep=' | ')
