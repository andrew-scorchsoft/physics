"""Rank-one cone gamma_aA=s_a t_A: quotient by 2x2 minors. Same tests."""
from eng import *
import pickle
out,ev,od=pickle.load(open('A.pkl','rb')); GR=basis.GR
YN={i:n for i,n in enumerate(EV) if n[0]=='y'}
def q(p,t=0):
    r=defaultdict(int)
    for (e,o),c in p.items():
        ys=[YN[i] for i in e if i in YN]; rest=tuple(i for i in e if i not in YN)
        r[(t,rest,tuple(sorted(n[1] for n in ys)),tuple(sorted(n[2] for n in ys)),o)]+=c
    return {k:v for k,v in r.items() if v}
has=lambda s,g:s[GR.index(g)]>0
for W2 in (8,12):
    B,D=out[W2]
    dims=[rk([q(p) for s,p in B[k]]) for k in (-2,-1,0)]
    for lab,ok in (('with c3',lambda s:True),('no c3',lambda s:not has(s,'C')),('inert F',lambda s:not(has(s,'C') or has(s,'p') or has(s,'q')))):
        I={k:[i for i,(s,p) in enumerate(B[k]) if ok(s)] for k in B}
        n={k:rk([q(B[k][i][1]) for i in I[k]]) for k in B}; r={k:rk([q(D[k][i]) for i in I[k]]) for k in B}
        if W2==12: assert n[0]-r[0]-r[-1]=={'with c3':4,'no c3':3,'inert F':0}[lab]
        print('cone weight',W2//2,lab,'dims',n,'ranks',r,'H0',n[0]-r[0]-r[-1],flush=True)
    vB=[viol(p) for s,p in B[0]]; vI=[viol(p) for p in D[-1]]
    n=rk([q(p) for s,p in B[0]])
    kR=n-rk([{**q(dp),**q(v,1)} for dp,v in zip(D[0],vB)])
    iR=rk([q(p) for p in D[-1]])-rk([q(v) for v in vI])
    print('cone weight',W2//2,'closed&disk rule',kR,'exact&disk rule',iR,'classes',kR-iR,flush=True)
    if W2==12: assert kR==iR
