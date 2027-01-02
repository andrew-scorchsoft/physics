"""Probe spectator: a second D3-brane (fields w',mu' and antifields), kept to bilinear order, no F', classical (order g^0 of the g-filtration).
H^0 at weight 6, spectator-degree 2: are there nontrivial deformations of how the spectator couples/gauge-transforms?"""
import sys; import os; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','..','blind'))
import alg
from alg import *
OLDCP=list(CP)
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
import basis
basis.GR+=['W','B','Ms','Ns','Q','R','Ws','Bs']
import coh, action as ac
from coh import *
CP.extend((VID[a],VID[b]) for a,b in NEWP)
grp=lambda n:n.rstrip('0123456789')
def prime(p):   # rename unprimed charged fields, reorder signs via mul
    out={}
    for (e,o),c in p.items():
        t={((),()):c}
        for i in e: n=EV[i]; t=mul(t,V(REN[grp(n)]+n[len(grp(n)):] if grp(n) in REN else n))
        for i in o: n=OD[i]; t=mul(t,V(REN[grp(n)]+n[len(grp(n)):] if grp(n) in REN else n))
        out=add(out,t)
    return out
PR=set(REN.values())
deg=lambda m:sum(grp(EV[i]) in PR for i in m[0])+sum(grp(OD[i]) in PR for i in m[1])
tr=lambda p:{m:c for m,c in p.items() if deg(m)<=2}
LL=ac.L; MP={k:prime(v) for k,v in ac.M.items()}
Sp=add(sc(1,ac.dot({k:add(ac.M[k],LL[k]) for k in LL},MP)))   # cross term of 1/2 (M+M'+L)^2
Sp=add(Sp,*[sc(CO[k],prime(P[k])) for k in P if k not in('quad','FI','sx','sc')])
Sp=add(Sp,sc(-1,ac.dot(ac.F,MP)))
Sp={m:c for m,c in Sp.items() if deg(m)==2}
Stot=add(coh.S,Sp)
assert tr(brS(Stot,Stot))=={}, 'spectator master equation'
print('spectator QME (tree in spectator, bilinear) OK; terms',len(Sp))
ALLn=[('e',i) for i in range(len(EV))]+[('o',i) for i in range(len(OD))]
GTn={v:brS(Stot,one(v)) for v in ALLn}
def DeltaOld(p): return add(*[sc(-1 if f[0]=='o' else 1, dL(dL(p,a),f)) for f,a in OLDCP])
def dl(p): return tr(deriv(p,GTn,True))  # classical: g*Delta raises the g-filtration, and dropping only the spectator's Delta is not nilpotent
# raising operators on primed fields
for E in RA:
    for v in ALLn: E.setdefault(v,{})
E=RA[0]
for X in 'WB': E[VID[X+'1']]=V(X+'0')
for X in ('Ws','Bs'): E[VID[X+'0']]=sc(-1,V(X+'1'))
for i in range(3):
    E=RA[i+1]
    for X in 'QR': E[VID[f'{X}{i+1}']]=V(f'{X}{i}')
    for X in ('Ms','Ns'): E[VID[f'{X}{i}']]=sc(-1,V(f'{X}{i+1}'))
for E in RA: assert deriv(Stot,E,False)=={}
plus=['W','Q','Bs','Ns']; minus=['B','R','Ws','Ms']
_sec=coh.sectors
def sec2(W2,gh):
    out=[]
    for s in _sec(W2,gh):
        d=dict(zip(GR,s))
        if sum(d[x] for x in plus)==1 and sum(d[x] for x in minus)==1: out.append(s)
    return out
coh.sectors=sec2
p0=2147483629
for W2 in (4,8,12):
    B={q:[p for s,p in invariants(W2,q)] for q in (-1,0,1)[:2]+((-2,) if W2==12 else ())}
    D={q:[dl(p) for p in B[q]] for q in B}
    for p in D[-1][:15]: assert dl(p)=={}
    r0,r1=rankp(D[0],p0),rankp(D[-1],p0)
    print('weight',W2//2,'dims gh-1,0',len(B[-1]),len(B[0]),'ranks',r1,r0,'H^0 =',len(B[0])-r0-r1,flush=True)
    if W2==12: sys.exit(0 if len(B[0])-r0-r1==0 else 1)
