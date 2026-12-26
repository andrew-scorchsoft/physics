"""Re-runs the decisive checks for T06-07 (one to two minutes). Needs numpy and g++. Exits 1 on any failure."""
import sys
from fractions import Fraction as Fr
import tides, classify, family, dyon_check, second_order, static_check as sc
bad=[]
def check(name,ok): print(('PASS ' if ok else 'FAIL ')+name,flush=True); bad.extend([] if ok else [name])
P=tides.PRIMES[:3]; C=[tides.Calc(p,4) for p in P]
def shift(l,ch,op): return tides.recon([-c.resf(l,('o',ch+'r'),('o',ch+'s'),[op],(2,))[op]*pow(c.normf(l,'o',ch,(2,)),-1,c.p)%c.p for c in C],P)
check('published vector shifts of arXiv 2403.00051 at Z=1: d7 {128/5,1536/35}, d8 {32/5,384/35}',
      [8*shift(1,'V','F2sq'),8*shift(3,'U','F2sq'),8*shift(1,'V','F4'),8*shift(3,'U','F4')]==[Fr(128,5),Fr(1536,35),Fr(32,5),Fr(384,35)])
r=C[0].resf(2,('e','Ur'),('e','Vs'),['R2','Ric2','Riem2','WFF'])
check('trivial terms invisible (R^2, Gauss-Bonnet), physical term visible',r['R2']==0 and (r['Riem2']-4*r['Ric2'])%P[0]==0 and r['WFF']!=0)
res,Ts=classify.report()
check('four derivatives: all 3 terms visible',all(v[0]==v[1] for k,v in res.items() if k[0]==4))
miss=[x for k,v in res.items() if k[0]==6 for x in v[2]]
check('six derivatives: exactly one invisible combination, K',miss==[{'WW_FF':'-1/2','FWWF':'-1','FF2_FbFb':'1'}] and sum(v[1]-v[0] for v in res.values())==1)
M=[a+[a[0]] for a in classify.matrix(Ts[0],['WFF_FF','dFF2'],True,True)]; check('planted duplicate lowers the rank',tides.rank(M,P[0])==2)
check('family L_f invisible for random n and l, with control',family.run(P[:2],1))
check('duality step confirmed directly on a dyon',dyon_check.test(2))
# independent pure-Python code, true fractions
bg={k:sc.background(sc.OPS[k]) for k in ('SS','FWWF','tower n=2')}; ok=True
for l in (Fr(2),Fr(22,7)):
    m={k:sc.mode(l,e) for k,e in (('Ur',l-1),('Us',-l),('Vr',l+1),('Vs',-l-2))}; E=dict(Ur=l-1,Us=-l,Vr=l+1,Vs=-l-2)
    for a,b in (('Ur','Us'),('Vr','Vs'),('Ur','Vs')): ok&=sc.residue(l,sc.OPS['tower n=2'],bg['tower n=2'],m[a],m[b],E[a],E[b])==0
    if l==2: ok&=sc.residue(l,sc.OPS['SS'],bg['SS'],m['Ur'],m['Vs'],1,-4)*Fr(2,5)==Fr(12,5) and sc.residue(l,sc.OPS['FWWF'],bg['FWWF'],m['Ur'],m['Vs'],1,-4)*Fr(2,5)==Fr(-516,25)
check('second implementation agrees and gives exact zero for K',ok)
# K is not a trivial term: integral of K outside a non-extremal hole, r=1 at the horizon, charge^2=q
def F(q): M=(1+q)/2; return q*q/9-28*(M*M/7-M*q/4+q*q/9)
check('K shifts the free energy of non-extremal holes, not extremal ones',F(Fr(1))==0 and all(F(q)==-(1-q)*(1-q/2) for q in (Fr(1,3),Fr(1,2),Fr(4,5))))
# second order in the tide: true fractions, separate program
for name,ok in second_order.decisive().items(): check(name,ok)
sys.exit(bool(bad))
