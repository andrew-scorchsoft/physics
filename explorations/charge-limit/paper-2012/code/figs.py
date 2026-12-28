import sys; sys.path.insert(0,'.')
from eps import parse
import numpy as np
D='../dl/x/'
def ticks(P,axis,x0,x1,edge,L=(180,200)):
    s=set()
    for c,d,l,p in P:
        if c==(0,0,0) and len(p)==2:
            a,b=p
            if axis=='x' and a[0]==b[0] and a[1]==edge and L[0]<=abs(b[1]-a[1])<=L[1] and x0<=a[0]<=x1: s.add(a[0])
            if axis=='y' and a[1]==b[1] and a[0]==edge and L[0]<=abs(b[0]-a[0])<=L[1]: s.add(a[1])
    return sorted(s)
for f,edges in (('small_q_m',(1778,8890)),('large_q_m',(1778,8890)),('omega_mass',(1778,8890)),('phase_diagram',(3330,))):
    P=parse(D+f+'.eps'); y0=min(p[0][1] for c,d,l,p in P if len(p)==2 and abs(p[0][0]-p[1][0])>5000)
    print(f,'y ticks',ticks(P,'y',0,1e9,edges[0],(100,300)))
    for e in edges: print('  xt',ticks(P,'x',e,e+(13500 if len(edges)==1 else 7112),y0,(100,300)))
