"""Checks: (1) masses and radii printed in Hebeler et al. Table 5 and 6 for their soft and stiff matter; (2) the published sharp limits for sound at light speed."""
import sys,re,numpy as np
from stars import *
rows={'soft':[],'stiff':[]}
for l in open(sys.argv[1]):
    f=l.split()
    try: v=[float(x) for x in f]
    except ValueError: continue
    if len(v)==17 and v[0]>1.1 and v[0]<3.4: rows['soft'].append((v[2],v[3],v[5],v[6])); rows['stiff'].append((v[12],v[13],v[15],v[16]))
for k in rows:
    r=np.array(rows[k]); a=k=='stiff'; P,E=nuclear(float(a),1.1); P=np.append(P,r[:,0]);E=np.append(E,r[:,1]); C=np.append(np.diff(P)/np.diff(E),.3)
    M,R,L=curve(P,E,C,r[:-1,0]*1.0000001,.006)
    for i in range(len(r)-1):
        if i%4==2: print(k,'pc %.1f'%r[i,0],'printed M %.2f R %.2f'%(r[i,3],r[i,2]),'mine M %.3f R %.3f L %.0f'%(M[i],R[i],L[i]))
# self-bound causal matter: C <= 0.3543 (Lindblom 1984; Haensel & Zdunik)
P=np.array([1e-9,1e4]);E=np.array([200.,200+1e4]);C=np.array([1.,1.]); pc=np.geomspace(50,800,300); M,R,L=curve(P,E,C,pc,.004); i=M.argmax(); print('causal self-bound: greatest compactness %.4f (published 0.3543)'%(1.476625*M[i]/R[i]), 'k2 check Lambda',round(L[i],3))
C[:]=1/3; E=np.array([200.,200+3e4]); M,R,L=curve(P,E,C,pc,.004); i=M.argmax(); print('sound^2=1/3 self-bound: %.4f (0.2707)'%(1.476625*M[i]/R[i]))
a=build(.3,1.1,[.2,.5,.3],[.0,.8,.3,.5]); 
import time; t=time.time(); s=stable(*a); print(time.time()-t,'s'); s2=stable(*a,dh=.002); print(np.abs(s[0][1]/s2[0][1]-1).max(),np.abs(s[0][2]/s2[0][2]-1).max())
