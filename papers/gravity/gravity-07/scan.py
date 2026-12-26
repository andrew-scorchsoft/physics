"""Solve ordinary flows, find the sound speed from thermodynamics and test the bound. Usage: scan.py [part] ; no part = merge.
Parts 0..3 can run at the same time. Writes scan-<part>.csv, then flows.csv."""
import csv,sys,glob,warnings
import numpy as np
from models import MOD,CH
from flow import row
from ident import cs_ident
F=['model','n','charge_parameter','phi_h','H','cs2','cs2_identity','vB2','bound','stable','phi_b_zeros']
def jobs():
    for D,Qs in ((MOD,[0.]),(CH,[.5,1.,2.,3.,3.4,4.5])):
        for nm,M in D.items():
            for Q in Qs:
                if Q*Q/2*M['K'][0](0.)>=-M['U'][0](0.)*1.6: continue
                for ph in (np.linspace(.2,8,40) if len(Qs)==1 else np.linspace(.3,6,14)): yield nm,M,Q,float(ph)
if len(sys.argv)>1:
    warnings.filterwarnings('ignore');part=int(sys.argv[1])
    with open('scan-%d.csv'%part,'w',newline='') as f:
        w=csv.writer(f);w.writerow(F)
        for i,(nm,M,Q,ph) in enumerate(jobs()):
            if i%4!=part: continue
            o=row(M,ph,Q)
            if o is None or not np.isfinite(o['cs2']): continue
            c=cs_ident(M,ph,Q)['cs2'] if o['stable'] else float('nan')
            w.writerow([nm,M['n'],Q,'%.4f'%ph]+['%.7g'%x for x in (o['H'],o['cs2'],c,o['vB2'],o['U'])]+[int(o['stable']),o['nze']])
else:
    R=[r for p in range(4) for r in csv.DictReader(open('scan-%d.csv'%p))]
    R.sort(key=lambda r:(r['model'],float(r['charge_parameter']),float(r['phi_h'])))
    with open('flows.csv','w',newline='') as f:
        w=csv.DictWriter(f,F);w.writeheader();w.writerows(R)
    st=[r for r in R if r['stable']=='1'];un=[r for r in R if r['stable']=='0']
    bad=lambda r:float(r['vB2'])<float(r['bound'])
    v=[r for r in st if bad(r)];z=[r for r in st if r['phi_b_zeros']=='0']
    dev=max(abs(float(r['cs2'])-float(r['cs2_identity'])) for r in z)
    neu=[r for r in st if float(r['charge_parameter'])==0]
    print('stable %d (neutral %d), violations %d; unstable %d, of which below the bound %d; max |thermo-identity| %.1e over %d'%(len(st),len(neu),len(v),len(un),sum(map(bad,un)),dev,len(z)))
    assert not v and dev<2e-3
    assert all(float(r['cs2'])<=float(r['vB2'])-(int(r['n'])-1)/(2*int(r['n']))+1e-9 for r in neu)
