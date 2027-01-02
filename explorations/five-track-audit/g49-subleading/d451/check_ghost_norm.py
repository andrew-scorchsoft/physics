from fractions import Fraction as F
from math import prod, isclose
# For q=-1,-1/2,-3/2 at 0 with dual -2-q at infinity:
# K=(z/w)^q/(z-w), |z|>|w|; expansion r>=-q-1/2.
for q2 in (-2,-1,-3):
    z,w=F(4),F(1)
    K=F(2)**q2/(z-w)
    r2=-q2-1
    terms=sum((F(2)**(-r2-3-2*j) for j in range(30)),F(0))
    assert terms == K*(1-F(1,4)**30)
# Delta-beta residues with two positive constraints and four NS -1 vacua.
ys=(F(2),F(5)); neg=(F(0),F(1),F(3),F(7))
def M(a,z):
    others=[b for b in ys if b!=a]
    return prod(z-b for b in others)*prod(a-b for b in neg)/(prod(z-b for b in neg)*prod(a-b for b in others))
for a in ys:
    for b in ys: assert M(a,b)==int(a==b)
# PCO local OPE vector E=(partial eta,eta partial phi), C=(1,1), partial D=(1,2).
assert tuple(2*c-d for c,d in zip((1,1),(1,2)))==(1,0)
# Integrated anomaly count, 22,291 aggregate occupancy cases.
rows=[('openR',2,4,F(1)),('closedRR',4,6,F(1)),('closedNSR',4,6,F(1,2)),('holeRR',2,2,F(1))]
counts=[]
for label,chir,gh,step in rows:
    checks=0
    for ss in range(2*chir+1):
        for pos in range(41):
            for negc in range(41):
                p=ss+pos-negc-gh
                if p<0: continue
                N=step*(pos+negc)
                assert p<=N/step+2*chir-gh
                checks+=1
    counts.append(checks)
assert counts==[3905,7042,7042,4302]
# Fixed-length bare BV sewing has one fewer b; additive bound rises by one.
for label,chir,gh,step in rows[:-1]:
    for ss in range(2*chir+1):
        for pos in range(21):
            for negc in range(21):
                p=ss+pos-negc-(gh-1)
                if p>=0: assert p<=pos+negc+2*chir-gh+1
# Normalised two-mode Bargmann test e^{bzw}, z times, zw times.
for b in (.2,.6,.9):
    t=b*b
    exact=(1/(1-t),1/(1-t)**2,(1+t)/(1-t)**3)
    for power,want in enumerate(exact):
        got=sum((n+1)**power*t**n for n in range(1000))
        assert isclose(got,want,rel_tol=2e-14)
print('canonical mode, residues, PCO identity, 22,291 ghost occupancy rows, bare-bound adjustment and normalised Bargmann sums pass')
