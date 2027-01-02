"""Claim C strengthened: D3 background law s phi,s psi,s c3 may itself be corrected at relative weight 2 by v6(sources).
In shifted variables S4 depends on sources only through F (sF=0), so S6_shifted is still closed; but in true variables
S6_true = S6_shifted(true) + chi*.v(phi)+lam*.v(psi)+c*.v(c3).  So violations of that form must be tolerated.  Any class then?"""
from eng import *
import pickle
out,ev,od=pickle.load(open('A.pkl','rb')); B,D=out[12]; W4=out[8]
YN={i:n for i,n in enumerate(EV) if n[0]=='y'}
def cone(p,t=0):
    r=defaultdict(int)
    for (e,o),c in p.items():
        ys=[YN[i] for i in e if i in YN]; rest=tuple(i for i in e if i not in YN)
        r[(t,rest,tuple(sorted(n[1] for n in ys)),tuple(sorted(n[2] for n in ys)),o)]+=c
    return {k:v for k,v in r.items() if v}
free=lambda p,t=0:{(t,)+k:v for k,v in p.items()}
def okv(m):
    n=nm(m); a=[x for x in n if x[:2] in('ls','xs','cs')]; rest=[x for x in n if x not in a]
    return len(a)==1 and all(x[0] in 'pqFCy' for x in rest)
v1=lambda p:{m:c for m,c in viol(p).items() if not okv(m)}
ok=True
vB=[v1(p) for s,p in B[0]]; vI=[v1(p) for p in D[-1]]
for nme,Q in (('free',free),('cone',cone)):
    n=rk([Q(p) for s,p in B[0]]); rim=rk([Q(p) for p in D[-1]])
    kR=n-rk([{**Q(a),**Q(b,1)} for a,b in zip(D[0],vB)]); iR=rim-rk([Q(p) for p in vI])
    print(nme,'closed&relaxed rule',kR,'exact',iR,'classes',kR-iR,flush=True); ok&=(kR==iR)
# leading weight: is the canonical map to standard form inside the rule?  exact&rule = d(K obeying rule)?
B4,D4=W4
iR=rk(D4[-1])-rk([viol(p) for p in D4[-1]])
KR=rk([{**free(viol(p),0),**free(dp,1)} for (s,p),dp in zip(B4[-1],D4[-1])])-rk([viol(p) for s,p in B4[-1]])
kR=len(B4[0])-rk([{**free(a),**free(viol(p),1)} for (s,p),a in zip(B4[0],D4[0])])
print('weight 4: closed&rule',kR,'exact&rule',iR,'d(K obeying rule)',KR); ok&=(iR==KR)
# rule is closed under the antibracket: sample products of rule-obeying cochains (true variables) 
import random
rnd=random.Random(3)
def rulebasis(Bk):
    K=kernel_full(compress([viol(p) for s,p in Bk])); return [comb(v,[p for s,p in Bk]) for v in K]
K4=rulebasis(B4[-1]); S4r=rulebasis(B4[0]); K6=rulebasis(B[-1])
nv=0
for a in K4+K6:
    for b in S4r:
        # brS is for even first argument
        br=brS(b,a); nv+=bool(viol(br))
print('brackets of rule-obeying pairs tested',len(K4+K6)*len(S4r),'violations',nv); ok&=(nv==0)
import sys; sys.exit(0 if ok else 1)
