"""Spectator hypermultiplet z (w',mu' and antifields), bilinear, coupled to the TRUE D(-1) multiplet (chi_t,lam_t,c_t,D_t=M+L): flux-free.
Covers a second D3 with no flux, and (SU(2)_L-singlet channel) the a'_{1s},M'_{1s} strings to a coincident spectator D-instanton."""
import sys,time
from eng import *
import eng
OLD=dict(GT)
H2=[1,-1]
for a in (0,1): reg(f'W{a}',0,2,0,1,H2[a],Z4,'W')
for a in (0,1): reg(f'B{a}',0,2,0,-1,H2[a],Z4,'B')
for A in range(4): reg(f'Ms{A}',0,5,-1,-1,0,e4(A,-1),'Ms')
for A in range(4): reg(f'Ns{A}',0,5,-1,1,0,e4(A,-1),'Ns')
for A in range(4): reg(f'Q{A}',1,3,0,1,0,e4(A),'Q')
for A in range(4): reg(f'R{A}',1,3,0,-1,0,e4(A),'R')
for a in (0,1): reg(f'Ws{a}',1,6,-1,-1,-H2[a],Z4,'Ws')
for a in (0,1): reg(f'Bs{a}',1,6,-1,1,-H2[a],Z4,'Bs')
REN={'w':'W','b':'B','ms':'Ms','ns':'Ns','m':'Q','n':'R','ws':'Ws','bs':'Bs'}
NEWP=[(f'W{a}',f'Ws{a}') for a in(0,1)]+[(f'B{a}',f'Bs{a}') for a in(0,1)]+[(f'Q{A}',f'Ms{A}') for A in range(4)]+[(f'R{A}',f'Ns{A}') for A in range(4)]
basis.GR+=['W','B','Ms','Ns','Q','R','Ws','Bs']; GR=basis.GR
CP.extend((VID[a],VID[b]) for a,b in NEWP)
grp=lambda n:n.rstrip('0123456789')
PM={}
for g,G in REN.items():
    for v in GROUPS[g]: PM[v]=V(G+INFO[v][6][len(g):])
up={v:add({((v[1],),()):1} if v[0]=='e' else {((),(v[1],)):1},w) for v,w in SUB.items()}  # shifted -> true multiplet
pr=lambda p:subst(subst(p,PM),up)
PRG=set(REN.values()); DS=[set(i for i,n in enumerate(EV) if grp(n) in PRG),set(i for i,n in enumerate(OD) if grp(n) in PRG)]
deg=lambda m:sum(i in DS[0] for i in m[0])+sum(i in DS[1] for i in m[1])
tr=lambda p:{m:c for m,c in p.items() if deg(m)<=2}
MP={k:subst(v,PM) for k,v in ac.M.items()}
Dt={k:add(ac.M[k],ac.L[k]) for k in ac.M}
Sp=add(ac.dot(Dt,MP),*[sc(CO[k],pr(P[k])) for k in P if k not in('quad','FI','sx','sc')])
Sp={m:c for m,c in Sp.items() if deg(m)==2}
Stot=add(coh.S,Sp)
AL=[('e',i) for i in range(len(EV))]+[('o',i) for i in range(len(OD))]
G2={v:brS(Stot,one(v)) for v in AL}
srcv=[v for v in AL if INFO[v][6][0] in 'pqC' ]
for v in AL:
    if v in srcv: G2[v]=OLD[v]
ext={v:(OLD[v] if v in srcv else {}) for v in AL}
mq=add(sc(half:=Fraction(1,2),brS(Stot,Stot)),deriv(Stot,ext,True))
assert tr(mq)=={}, ('spectator QME',len(tr(mq)))
print('spectator master equation with D3 source multiplet: OK, bilinear terms',len(Sp))
for E in RA:
    for v in AL: E.setdefault(v,{})
E=RA[0]
for X in 'WB': E[VID[X+'1']]=V(X+'0')
for X in ('Ws','Bs'): E[VID[X+'0']]=sc(-1,V(X+'1'))
for i in range(3):
    E=RA[i+1]
    for X in 'QR': E[VID[f'{X}{i+1}']]=V(f'{X}{i}')
    for X in ('Ms','Ns'): E[VID[f'{X}{i}']]=sc(-1,V(f'{X}{i+1}'))
for E in RA: assert deriv(Stot,E,False)=={}
dl=lambda p:tr(deriv(p,G2,True))
plus=['W','Q','Bs','Ns']; minus=['B','R','Ws','Ms']
_sec=sectors
def sec2(W2,gh):
    return [s for s in _sec(W2,gh) if (lambda d:sum(d[x] for x in plus)==1 and sum(d[x] for x in minus)==1 and d['g']==0)(dict(zip(GR,s)))]
coh.sectors=sec2
# disk rule: D3 source (true variables) needs an active D3-D(-1) letter; spectator letters do not count (upper case)
def viol2(p): return {m:c for m,c in subst(p,TRUE).items() if any(x[0] in 'pqFC' for x in nm(m)) and not any(x[0] in 'wbmn' for x in nm(m))}
YN={i for i,n in enumerate(EV) if n[0]=='y'}
def qc(p,t=0):
    r=defaultdict(int)
    for (e,o),c in p.items():
        ys=[EV[i] for i in e if i in YN]; rest=tuple(i for i in e if i not in YN)
        r[(t,rest,tuple(sorted(n[1] for n in ys)),tuple(sorted(n[2] for n in ys)),o)]+=c
    return {k:v for k,v in r.items() if v}
fr=lambda p,t=0:{(t,)+k:v for k,v in p.items()}
if __name__=='__main__':
    ok=True; t=time.time()
    for W2 in (4,8,12):
        B={k:[p for s,p in invariants(W2,k)] for k in (-1,0)}; D={k:[dl(p) for p in B[k]] for k in B}
        for p in D[-1][:25]: assert dl(p)=={}
        vB=[viol2(p) for p in B[0]]; vI=[viol2(p) for p in D[-1]]
        for nme,Q in (('free',fr),('cone',qc)):
            n=rk([Q(p) for p in B[0]]); rim=rk([Q(p) for p in D[-1]])
            h=n-rk([Q(p) for p in D[0]])-rim
            kR=n-rk([{**Q(a),**Q(b,1)} for a,b in zip(D[0],vB)]); iR=rim-rk([Q(p) for p in vI])
            print('weight',W2//2,nme,'dims',len(B[-1]),n,'H0',h,'| closed&rule',kR,'exact&rule',iR,'classes',kR-iR,round(time.time()-t),flush=True)
            if W2 in(4,12): ok&=(kR==iR)
    sys.exit(0 if ok else 1)
