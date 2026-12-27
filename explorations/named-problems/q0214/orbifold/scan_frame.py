"""Scan all lifts of one frame, stopping at the first level-matching failure. usage: scan_frame.py frame step"""
from test_frames import *; from collections import Counter
nm,step=sys.argv[1],int(sys.argv[2]); s=Setup(*FR[nm]); L=list(s.lifts()); print(nm,'lifts',len(L),'step',step,flush=True)
G0=Group([L[0][1],L[0][2]]); Z=cycles(G0.tab); c=Counter(); q,h,z=F(1,4),F(1,2),F(0)
for n,(kk,i,j) in enumerate(L):
    if n%step: continue
    bad=None
    for x,g in (('-1',i*i),('i',i),('j',j),('k',i*j)):
        S=Sector(s.L,g,[h,-h,z,z],[F(1),z,z,z],2) if x=='-1' else Sector(s.L,g,[q,-q,z,z],[h,z,z,z],4)
        if not s.levelmatch(S): bad=x; break
    if bad: c['level matching fails at '+bad]+=1; continue
    al=alpha(s.L,G0,Group([i,j])); v=max((sum(a*al(*x) for x,a in w.items())%1 for w in Z),key=lambda t:t.denominator)
    r=s.spectrum(i,j); c['rel.anomaly order %d '%v.denominator+' '.join('%s:h/2=%.2f,V=%.2f'%(x,r[x][0].real/2,r[x][1].real/4) for x in ('-1','i','j','k'))]+=1
for k,v in sorted(c.items()): print(v,k)
