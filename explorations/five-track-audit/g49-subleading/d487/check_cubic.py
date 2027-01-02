import sympy as s
from itertools import product
x,y,R,yp,xp,yp2,p,a,d,b=s.symbols('x y R yp xp yp2 p a d b',nonzero=True)
def wick(g):
    rank={'c':0,'b':1,'eta':2,'xi':3}
    sig=(-1)**sum(rank[a]>rank[b] for j,(a,_) in enumerate(g) for b,_ in g[j+1:])
    ls={k:[z for j,z in g if j==k] for k in rank}
    vand=lambda z:s.prod(z[i]-z[j] for i in range(len(z)) for j in range(i+1,len(z)))
    c,b,e,r=(ls[k] for k in ('c','b','eta','xi'))
    if len(c)!=len(b)+3 or len(e)!=len(r):return 0
    return sig*vand(c)*vand(b)*vand(e)*vand(r)/s.prod((z-w)for z in c for w in b)/s.prod((z-w)for z in e for w in r)
phi=lambda qs:s.prod((x-y)**(-qx*qy) for i,(x,qx) in enumerate(qs) for y,qy in qs[i+1:])
g=[('c',x),('xi',xp),('c',y),('c',yp),('xi',yp2),('c',R),('eta',R),('eta',a),('b',b)]
F=wick(g)*phi([(x,-2),(y,-2),(d,2)])
F=s.factor(s.diff(F,xp,yp2,yp).subs({xp:x,yp2:y,yp:y}))
print('before split',s.factor(s.limit(F,R,s.oo)))
G=s.factor(-(2*s.diff(F,a)+s.diff(F,d)+s.diff(F,b)).subs({a:p,d:p,b:p})/4)
G=s.factor(s.limit(G.subs({x:0,y:1}),R,s.oo))
print('Y(0),B(1),C(inf) cubic',G,'orbit',s.factor(sum(G.subs(p,t) for t in [s.Rational(1,2),2,-1])/3))

assert s.factor(G-(2*p**2-p+1)/(4*(p-1)))==0
assert s.factor(sum(G.subs(p,t) for t in [s.Rational(1,2),2,-1])/3)==s.Rational(1,4)
print("PASS cubic orbit")
