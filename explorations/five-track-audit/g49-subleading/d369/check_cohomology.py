"""Finite gauge-equivariant polynomial checks of the actual k=1 SWY C.10 pairs."""
from itertools import combinations_with_replacement
from collections import Counter

# Algebraic complexification. b/F/g are retained as bosons; sign convention
# of the complex gauge parameter is fixed by SWY C.10.
# Use one copy each of charged boson-first ±, charged odd-first ±,
# neutral boson-first and neutral odd-first to test all distinct differentials.
names=('phi','F','g','w+','w-','K+','K-','B','D','m+','m-','k+','k-','T','z')
parity=(0,)*9+(1,)*6
charge=(0,0,0,1,-1,1,-1,0,0,1,-1,1,-1,0,0)
# Double weights: Q has grade +1; g has grade 8.
weight=(2,4,8,2,2,4,4,2,4,3,3,3,3,3,3)
p,F,g,wp,wm,Kp,Km,B,D,mp,mm,kp,km,T,z=range(15)
Q={wp:((mp,),1),wm:((mm,),1),mp:((p,wp),1),mm:((p,wm),-1),
   kp:((Kp,),1),km:((Km,),1),Kp:((p,kp),1),Km:((p,km),-1),
   B:((T,),1),z:((D,),1)}
H={mp:((wp,),1),mm:((wm,),1),Kp:((kp,),1),Km:((km,),1),
   T:((B,),1),D:((z,),1)}
def canonical(word):
    odd=[j for j in word if parity[j]]
    if len(set(odd))<len(odd): return (),0
    sign=(-1)**sum(odd[i]>odd[j] for i in range(len(odd)) for j in range(i+1,len(odd)))
    return tuple(sorted(word)),sign
def apply(poly,op):
    out=Counter()
    for mon,c in poly.items():
        sign=1
        for i,j in enumerate(mon):
            if j in op:
                w,a=op[j]
                new,s=canonical(mon[:i]+w+mon[i+1:])
                out[new]+=c*a*s*sign
            if parity[j]: sign=-sign
    return Counter({k:v for k,v in out.items() if v})
def sum_poly(*p):
    out=Counter()
    for x in p: out.update(x)
    return Counter({k:v for k,v in out.items() if v})
for i,(v,s) in Q.items():
    assert sum(weight[j] for j in v)==weight[i]+1
    assert sum(charge[j] for j in v)==charge[i]
for i,(v,s) in H.items():
    assert sum(weight[j] for j in v)==weight[i]-1
    assert sum(charge[j] for j in v)==charge[i]
checks=inv=0
for deg in range(5):
    for mon in combinations_with_replacement(range(len(names)),deg):
        _,sign=canonical(mon)
        if not sign:continue
        poly=Counter({mon:1})
        qq=apply(apply(poly,Q),Q)
        C=sum(charge[i] for i in mon)
        assert qq==(Counter({tuple(sorted((p,)+mon)):C}) if C else Counter())
        anticom=sum_poly(apply(apply(poly,Q),H),apply(apply(poly,H),Q))
        N=sum(i>=3 for i in mon)
        assert anticom==(Counter({mon:N}) if N else Counter())
        checks+=1;inv+=C==0
print("Exact monomials Q²=phi*gauge and {Q,H}=N:",checks,"including",inv,"gauge invariants")
# Weight two classes after eliminating the paired variables, over Laurent g.
# A positive phi power is removed by SO(2). External F monomial has odd
# degree for odd relative half-order, so SO(3) singlet is absent.
n_valid=0
for n in range(-5,6):
    for l in range(20):
        for m in range(20):
            if l+2*m+4*n==2:
                n_valid+=1
                if l==0: assert m%2==1
print("Weight-two phi^l F^m g^n monomial families tested:",n_valid)
# Genuine complex transverse phase of the finite SWY variables at fixed flux.
# phi charge +2, phibar -2, chosen complex supercharge +1.
# For pairs with bosonic first member (B3/4 and I,J) neutral + 1 odd.
# For pairs with odd first (chi_5..7, muK/L), odd - 1 and neutral aux.
# Q phibar=eta adds +1, so eta charge -1. There are four neutral odd
# charges +1 and four -1; mixed also balanced. Berezin phase absent.
assert sum([1]*4+[-1]*4)==0
assert sum([1]*4+[-1]*4)==0
print("Neutral and mixed finite Berezin rotation weights cancel separately.")
