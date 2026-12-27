"""Control for locus.py: which momenta along the axes and e4 carry massless -1-sector states, before projection."""
from locus import *
for fr,ts in (('5d-111',(0,)),('5d-111p',(21,30,0))):
    s=Setup(*FR[fr]); L=dict(enumerate(s.lifts())); e4=[0]*s.N; e4[-1]=1
    for t in ts:
        k,i,j=L[t]; base=list(s.ax); s.ax=base+[e4]; S=s.secs(i,j)
        for nm,b,axs in (('-1',0,[0,1,2,3]),('-1',1,[0,1,2,3]),('i',2,[0,3]),('j',2,[1,3]),('k',2,[2,3])):
            sec=S[nm]; c,l,r=sec.transform(1 if nm=='-1' else 2,b if nm=='-1' else 1); print(fr,t,nm,b,[([str(x) for x in p],str(n),complex(np.round(z,3))) for p,n,z in s.light(sec,c,axs)][:14])
        s.ax=base; print('  counts',full(s,i,j,e4),flush=True)
