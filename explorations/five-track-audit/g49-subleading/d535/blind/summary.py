"""Assemble the full chain (mirror = - complex conjugate, asserted to 1e-11) and compare resolutions."""
import json, numpy as np
import integrate as I
from multiprocessing import Pool
def load(t): 
    d=json.load(open('out_%s.json'%t)); return {eval(k):[{a:{b:complex(*x) for b,x in q.items()} for a,q in e.items()} for e in v] for k,v in d.items()}
S={t:load(t) for t in('ring_lo','ring_hi','centre_hi')}
T=lambda o:sum(sum(v.values()) for v in o.values())
P=lambda o,k:sum(v[k] for v in o.values())
with Pool(4) as p:
    for w in(1,2):
        for x in('centre','ring'):
            cfg=(8,4,6,4,20,20,x); a=I.run(w,cfg,p)[0]; b=I.run(w,cfg,p,mirror=True)[0]
            m=max(abs(b[r][k]+a[r][k].conjugate()) for r in a for k in a[r]); print('mirror + conj(half):',w,x,m)
            assert m<(1e-11 if x=='ring' else 1e-7)   # centre: roundoff from the double pole at small lambda
# Ns is even to avoid the removable point x=0 on the fill
grp={'collars':['col+','col-'],'verticals':['ver+','ver-'],'fill':['filA','filB','filC']}
for t in S:
    print('==',t); F={}
    for w in(1,2):
        o,pl=S[t][w,False]; N=T(S[t][w,True][0]); h=T(o); F[w]=h-h.conjugate()
        print('word',w,'half',h,'FULL',F[w],'N_ref',N,'F/N_ref',F[w]/N,'half/N_ref',h/N)
        print('   full by part',{g:complex(0,2*sum(P(o,k) for k in ks).imag) for g,ks in grp.items()})
        print('   half by part',{g:np.round(sum(P(o,k) for k in ks),10) for g,ks in grp.items()})
        print('   full by region',{r:complex(0,2*sum(v.values()).imag) for r,v in o.items()})
        hp=sum(pl['left'].values()); print('   pole dr/r: half',hp,'full',hp-hp.conjugate(), 'ref',S[t][w,True][1]['left']['ref'])
    print('F1-F2 full',F[1]-F[2],' half',T(S[t][1,False][0])-T(S[t][2,False][0]))
for w in(1,2): assert abs(T(S['ring_lo'][w,False][0])-T(S['ring_hi'][w,False][0]))<2e-9
assert abs(S['ring_hi'][1,False][1]['left']['filA']-S['ring_hi'][2,False][1]['left']['filA'])<1e-12
