"""Hunt for an odd number of families with two_adic.py. python hunt.py [seconds]
Block A: controls that must give odd N.  Block B: SL(n,C), every weight of V half-integer spin.
Block C: SL(n,R) and SL(n/2,H), where V is its own conjugate."""
import random, sys, time
from collections import Counter
from two_adic import *
R=random.Random(5); T=float(sys.argv[1]) if len(sys.argv)>1 else 200
D=k(1,2,0); q=lambda y,x=0:k(1,1,y,x)+k(1,1,-y,-x)
FIVE=k(-3,1,2)+k(1,2,-3); TEN=k(3,2,1)+k(-3,1,-4)+k(1,1,6)
QUAD=k(3,1,1)+k(1,1,-3)
def show(tag,V,rank,**kw):
    t=time.time(); n,c,v=solve(V,rank,**kw); print(f'{tag:46s} n={n:3d} rank<={rank} multiplets={c:4d} v2(N)={"none" if v is None else v}  {time.time()-t:.1f}s',flush=True); return v
def repair(V):
    """add one charged singlet doublet so that V has determinant one"""
    y=sum(w[5] for w in weights(V)); x=sum(w[6] for w in weights(V)); assert y%2==0 and x==0
    return V+([(1,2,[(0,0,0,-y//2,0)])] if y else [])
if __name__=='__main__':
    print('A. controls: odd N should appear')
    assert show('(2,1)16, no anomaly rule',[(2,1,F16)],3,anom=False)==0
    V12=[(2,1,D),(1,2,q(3)),(1,1,QUAD)]
    assert show('wave 2 V12 (mixed spins), anomaly-free',V12,2)==0
    assert show('SL(22,C) 3(2,1)+16, anomaly-free',[(2,1,3*ONE),(1,1,F16)],2)==0
    assert show('SL(64,R), no anomaly rule',[(2,1,F16),(1,2,neg(F16))],3,two=False,anom=False)==0
    print('B. SL(n,C), half-integer spin only: v2(N) must be at least 1')
    fixed={
     'Pati-Salam split between chiralities':([(2,1,k(3,2,1)+k(1,2,-3)),(1,2,neg(k(-3,1,-4)+k(-3,1,2)+k(1,1,6)+ONE))],4),
     '(2,1)10 + (1,2)5':([(2,1,TEN),(1,2,neg(FIVE))],4),
     '(2,1)5bar only':([(2,1,FIVE)],4),
     '(2,1)Q + (1,2)(rest)':([(2,1,k(3,2,1)),(1,2,neg(k(-3,1,-4)+k(-3,1,2)+k(1,2,-3)+k(1,1,6)))],4),
     '(2,1)(16 + octet)':([(2,1,F16+k(8,1,0))],3),
     '(2,1)16 + (1,2)(weak triplet)':([(2,1,F16),(1,2,k(1,3,0))],3),
     '(2,1)16 + (1,2)(charges 1/2)':([(2,1,F16),(1,2,q(3))],4),
     '(2,1)(16+charges 1/4)':([(2,1,F16+q(1.5))],3),
     '(2,1)16 + (1,2)(irrational charge)':([(2,1,F16),(1,2,q(0,1))],3),
     '(2,1)(16+doublet, charge 1/2)':([(2,1,F16+k(1,2,3)+k(1,2,-3))],3),
     '(2,1)16 + (2,3)1':([(2,1,F16),(2,3,ONE)],3),
     '(2,1)16 + (4,1)1 + (1,2)1':([(2,1,F16),(4,1,ONE),(1,2,ONE)],3),
     '(2,1)3x5bar + (1,2)3x10*':([(2,1,3*FIVE),(1,2,3*neg(TEN))],2),
     '(2,1)(quartet) + (1,2)(doublet+charges)':([(2,1,QUAD),(1,2,D+q(3))],5),
     '(2,1)(quartet) + (1,2)(doublet)':([(2,1,QUAD),(1,2,D)],5),
     '(2,1)(quartet+doublet) + (1,2)charges':([(2,1,QUAD+D),(1,2,q(3))],5),
     '(2,1)(3_{-1/3}+doublet_{1/2}) + (1,2)1':([(2,1,neg(FIVE)),(1,2,ONE)],4),
    }
    for nm,(V,r) in fixed.items():
        v=show(nm,repair(V),r); assert v is None or v>=1,'COUNTEREXAMPLE'
    pool=[F16,F,TEN,FIVE,neg(FIVE),ONE,D,q(3),q(1),q(2),q(6),q(0,1),k(8,1,0),k(1,3,0),k(3,1,1)+k(-3,1,-1),k(3,1,-2)+k(-3,1,2),
          k(3,1,1)+k(1,1,-3),k(3,2,1),k(-3,1,-4)+k(-3,1,2),k(1,2,-3),k(3,1,-2)+k(1,1,6)]
    lor=[(2,1)]*4+[(1,2)]*4+[(4,1),(2,3),(3,2)]
    t0=time.time(); c=Counter(); fam=0
    while time.time()-t0<T:
        V=[]
        if R.random()<.6:                      # make families likely: F split at random between the halves
            for part in (k(3,2,1),k(-3,1,-4),k(-3,1,2),k(1,2,-3),k(1,1,6)):
                V.append((2,1,part) if R.random()<.5 else (1,2,neg(part)))
        for _ in range(R.randint(0,3)): V.append(R.choice(lor)+(R.choice(pool),))
        y=sum(w[5] for w in weights(V))        # tenths of 6Y, repair the determinant
        if y%2 or not V: continue
        if y: V.append(R.choice([(2,1),(1,2)])+([(0,0,0,-y//2,0)],))
        n=len(weights(V))
        if not 14<=n<=60: continue
        n,m,v=solve(V,3); c[str(v)]+=1
        assert v is None or v>=1,('COUNTEREXAMPLE',V)
    print('   random V, rank<=3: v2(N) counts',dict(c))
    print('C. SL(n,R) and SL(n/2,H)')
    for nm,A,r in (('(2,1)16+c.c.',F16,4),('(2,1)(10+5)+c.c.',TEN+neg(FIVE),4),('(2,1)10+c.c.',TEN,5),('(2,1)5+c.c.',FIVE,5),
                   ('(2,1)(16+1)+c.c.',F16+ONE,4),('(2,1)quartet+doublet+c.c.',QUAD+D,5),('(2,1)(15+charges 1/2)+c.c.',F+q(3),4)):
        V=[(2,1,A),(1,2,neg(A))]
        try: v=show(nm,V,r,two=False); assert v is None or v>=1
        except AssertionError as e: print(nm,e)
        try: show('   same, no anomaly rule',V,r,two=False,anom=False)
        except AssertionError as e: print(nm,e)
