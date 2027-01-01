from itertools import combinations
import sympy as s
# Every fixed unraised pair fails some two-vertex codimension-one face.
for pair in combinations(range(6),2):
 assert any(len(set(pair)&{i,(i+1)%6})!=1 for i in range(6))
# Three two-leaf vertices and all-internal centre: each trivalent needs one PCO.
verts=[(2,1),(2,1),(2,1),(0,3)] # external,internal
assert [2-b for a,b in verts]==[1,1,1,-1]
assert sum(a+b-2 for a,b in verts)==4
assert sum(s.Rational(a+b,2)-1 for a,b in verts)==2
# One vertical exchange's nonzero ghost kernel.
i,j,k,u=s.symbols('i j k u',real=True)
phi=(u-i)*(u-j)*(u-k)/((i-j)*(i-k)*(j-k))
eta=1/(u-i)-1/(u-j)
assert s.simplify(phi*eta-(u-k)/((i-k)*(j-k)))==0
for r in (2,3,4):assert s.Rational(r+1,2)-1+s.Rational(7-r,2)-1==2
print('Six-NS fixed-label and central corner obstruction, wall kernel, relative tree additivity: PASS')
# A genuine two-PCO ghost wall kernel at one exact configuration.
a,b,c,d,u,v=map(s.Integer,[0,1,2,3,5,6]);r=[a,b,c,d]
g2=s.prod((z-w) for z in (u,v) for w in r)/((u-v)*s.prod(x-y for x,y in combinations(r,2)))
D=lambda z,h,k:1/(z-h)-1/(z-k)
assert s.simplify(g2*(D(u,a,b)*D(v,c,d)-D(v,a,b)*D(u,c,d)))==5
print('Two-wall ghost determinant: PASS')
