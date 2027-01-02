"""Real S4 (engine: copy of the repository blind engine, gamma=0 part). Is V - T = kappa T + trivial uniquely split?
If a combination of kappa c c* and trivial generators left the U(1) law unchanged, kappa would be ambiguous as in toy_bv.py."""
import sys,os; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','..','blind'))
from coh import *
from resp import *
ny=lambda m:any(EV[i][0]=='y' for i in m[0]); hasF=lambda m:any(EV[i][0]=='F' for i in m[0]); C=VID['c'][1]
gp=lambda s:' '.join(f'{a}^{b}' for a,b in zip(GR,s) if b)
K=[(gp(s),p) for s,p in invariants(12,-1) if not any(ny(m) for m in p)]
im=[{m:v for m,v in delta(p).items() if not ny(m)} for _,p in K]
typ=[('kappa' if 'cs' in n else 'omega' if 'c^1' in n.split() else 'u') for n,_ in K]
print(len(K),'generators:',{t:typ.count(t) for t in set(typ)}); print('omega type:',[n for (n,_),t in zip(K,typ) if t=='omega'])
c=lambda q,f:{m:v for m,v in q.items() if C in m[1] and f(m)}
bos=lambda m:not any(OD[i][0] in 'mnl' for i in m[1]) and not any(EV[i][:2] in('ms','ns','ls') for i in m[0])
for lab,f in (('all F',lambda m:True),('F=0',lambda m:not hasF(m)),('F=0, rows c w w* only (no fermions)',lambda m:not hasF(m) and bos(m)),('generic F, rows c w w* only',bos)):
    A={t:[c(q,f) for q,x in zip(im,typ) if x==t] for t in ('kappa','omega','u')}
    rk,ro,rt=rank(A['kappa']),rank(A['omega']),rank(A['kappa']+A['omega']); print(f'{lab}: rank kappa {rk}, omega {ro}, together {rt} -> kappa',('unique' if rk==2 and rk+ro==rt else 'NOT unique'),'; u type changes law:',rank(A['u']))
z=lambda q:all(o==0 and e==0 and not dv for o,e,dv in response({m:v for m,v in q.items() if C not in m[1]},3))
print('body response: every omega and u generator zero:',all(z(q) for q,t in zip(im,typ) if t!='kappa'),'; kappa generators nonzero:',all(not z(q) for q,t in zip(im,typ) if t=='kappa'))
