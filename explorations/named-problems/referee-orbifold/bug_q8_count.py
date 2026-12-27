import sys; sys.path.insert(0,'../q0214/orbifold')
from q8 import *
H=sp.Rational(1,2)
s=Setup(1,[[H,-H,H,H,0,0],[-H,H,H,H,0,0],[H,H,H,-H,1,0]])
for n,(k,i,j) in enumerate(s.lifts()):
    if n==0: break
S=s.secs(i,j)
for b in (0,1): print('-1 trace b',b,s.count(S['-1'],1,b,[0,1,2]))
for x,axs in (('i',[0]),('j',[1]),('k',[2])):
    for b in (1,3): print(x,b,s.count(S[x],2,b,axs),'word',word(2,b,4), 'light',s.light(S[x],S[x].transform(2,b)[0],axs)[:3])
sec=S['i']
c,l,r=sec.transform(2,1); print('c max',np.unique(np.round(c,4)),'L0',gso_series(l,0,0),'R',gso_series(r,0,0),gso_series(r,1,0))
t,n,z=s.light(S['i'],S['i'].transform(2,1)[0],[0])[0]; rn=gso_series(S['i'].transform(2,1)[2],0,0)
print('type of n',type(n),'lookup as used:',rn.get(-n/2,0),' lookup as Fraction:',rn.get(F(-1,2),0), 'hash eq', hash(-n/2)==hash(F(-1,2)), (-n/2)==F(-1,2))
from collections import Counter
fr=lambda q:F(int(sp.Rational(q).p),int(sp.Rational(q).q))
s.ax=[[fr(q) for q in a] for a in s.ax]
cnt=Counter()
for m,(k,i,j) in enumerate(s.lifts()):
    r=s.spectrum(i,j)
    if not all(r['lm'].values()): continue
    key=' '.join(x+': n_H %.2f n_V %.2f'%(r[x][0].real/4 if 0 else r[x][0].real/2/2,r[x][1].real/4) for x in ('-1','i','j','k')); cnt[key]+=1
    if m in (0,21): print('lift',m,{x:np.round(r[x],3) for x in ('-1','i','j','k')},flush=True)
print(cnt)
