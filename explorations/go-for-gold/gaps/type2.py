"""Type II on T^4 (perturbative symmetries) keeping at least 16 supercharges, twisted on a circle: k along circle momentum.
Case 1: right-movers untouched; left angles from rotations of W(E8) elements of rank <=4 (Volpato 1403.2410 / Carter classes).  Case 2: left (t,t), right (u,u)."""
from fractions import Fraction as F
from math import gcd,lcm
from conway8 import kof
h=F(1,2)
def go(L,R,tag):
    N=1
    for x in L|R:N=lcm(N,x.denominator)
    S={int(((x+y)%1)*N) for x in L for y in R};return kof(S,N),N,str(F(N-len(S),N)),tag
res=[]
rk={'1':(F(0),F(0)),'A2':(F(1,3),F(0)),'2A1':(h,F(0)),'A4':(F(1,5),F(2,5)),'D4':(F(1,6),h),'D4(a1)':(F(1,4),F(1,4)),'A3+A1':(F(1,4),h),'2A2':(F(1,3),F(1,3)),'A2+2A1':(F(1,3),h),'4A1':(h,h)}
for n,(a,b) in rk.items():
    for s in (F(0),h):
        L={F(0)}|{x%1 for x in (a,-a,b,-b,(a+b)/2+s,-(a+b)/2+s,(a-b)/2+s,(b-a)/2+s)}
        res.append(go(L,{F(0)},(n,'lift',str(s))))
pairs=[(F(1,m),F(u,m)) for m in (5,8,10,12) for u in range(2,m//2+1) if gcd(u,m)==1]+[(F(1,m),F(1,m)) for m in (2,3,4,6)]+[(F(1,a),F(1,b)) for a,b in ((1,2),(1,3),(1,4),(2,4),(2,6),(3,6))]
for t,u in pairs: res.append(go({F(0),t%1,-t%1},{F(0),u%1,-u%1},('L,R angles',str(t),str(u))))
for r in sorted(res,reverse=True)[:8]: print(r)
