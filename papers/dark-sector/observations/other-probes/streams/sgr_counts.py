"""Audit how two overlapping published RR Lyrae selections alter Sgr arm counts.

Offline: python sgr_counts.py. Rebuild the degree-binned input from the CDS
release with python sgr_counts.py --refresh or --catalogue path/to/ramos.tsv.
"""
import argparse
import csv
import hashlib
import json
import urllib.request
from collections import Counter
from pathlib import Path
import numpy as np

ROOT=Path(__file__).parent
URL=('https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J/A%2BA/638/A104/tablee1'
     '&-out=GaiaDR2,GLONS,GLATS,GLAT,d,Gmag,Sample&-out.max=unlimited')
WINDOWS=((30,100),(20,80),(25,75),(40,90),(50,80))

def prepare(raw):
    rows=[r.split() for r in raw.decode('utf8').splitlines()
          if r.strip() and r.strip()[0].isdigit()]
    rows.sort(key=lambda r:int(r[0]))
    assert len(rows)==11721 and len({r[0] for r in rows})==11721
    # GLONS quotes to 1e-6 degree. Membership checks at exact boundaries are part
    # of the fixed-input validation; no selected object lies on one.
    edges={n for pair in WINDOWS for n in pair}
    bins=Counter()
    for _,lon,_,_,_,_,s in rows:
        lon=float(lon)
        assert abs(lon) not in edges
        bins[int(np.floor(lon)),int(s)]+=1
    with (ROOT/'ramos_counts_by_degree.csv').open('w') as f:
        w=csv.writer(f); w.writerow(['longitude_floor_deg','strip_only','pole_only','both'])
        for angle in range(min(i for i,_ in bins),max(i for i,_ in bins)+1):
            w.writerow([angle,bins[angle,1],bins[angle,10],bins[angle,11]])
    # Timestamp-free digest of the complete selected columns of the source table.
    digest=hashlib.sha256(('\n'.join('\t'.join(r) for r in rows)+'\n').encode()).hexdigest()
    return digest

def summarise():
    a=np.loadtxt(ROOT/'ramos_counts_by_degree.csv',delimiter=',',skiprows=1,dtype=int)
    l=a[:,0]; both=a[:,3]; strip=a[:,1]+both; pole=a[:,2]+both
    assert (sum(strip),sum(pole),sum(both))==(11677,6608,6564)
    out=[]
    for lo,hi in WINDOWS:
        lead=(l>=lo)&(l<hi); trail=(l>=-hi)&(l< -lo)
        r={'abs_longitude_min':lo,'abs_longitude_max':hi}
        for name,b in [('strip',strip),('pole',pole),('both',both)]:
            p,m=int(b[lead].sum()),int(b[trail].sum())
            r[name]={'leading':p,'trailing':m,'selected_ratio':p/m}
        # Necessary condition only: intrinsic R <= .2 implies p_lead*c_trail <= .2/r_obs.
        for key in ('strip','pole'):
            r[key]['max_purityL_times_completenessT_if_R_le_0p2']=.2/r[key]['selected_ratio']
        r['strip_passing_both_leading']=r['both']['leading']/r['strip']['leading']
        r['strip_passing_both_trailing']=r['both']['trailing']/r['strip']['trailing']
        r['ratio_broad_over_strict']=r['strip']['selected_ratio']/r['pole']['selected_ratio']
        out.append(r)
    (ROOT/'sgr_counts.json').write_text(json.dumps(out,indent=2)+'\n')

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);g=p.add_mutually_exclusive_group()
    g.add_argument('--refresh',action='store_true')
    g.add_argument('--catalogue',type=Path)
    args=p.parse_args()
    if args.refresh or args.catalogue:
        raw=args.catalogue.read_bytes() if args.catalogue else urllib.request.urlopen(URL,timeout=60).read()
        digest=prepare(raw)
        print('Canonical extract SHA-256:',digest)
    summarise()
