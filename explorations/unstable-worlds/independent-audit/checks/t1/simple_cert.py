"""Exact certificate for the smaller-integer trials."""
import os,sys,json
from fractions import Fraction as Fr
sys.path[:0]=[os.path.abspath('b1'),os.path.abspath('.')]; os.chdir('b1')
from gram import *
os.chdir('..')
from flint import fmpq
import signs
pr=lambda u,v:[u[i]*v[i] for i in range(3)]
sc=lambda c,v:[c*t for t in v]
ad=lambda *l:[red(sum((t[i] for t in l),ZERO)) for i in range(3)]
Sx=sum(x,ZERO);ab=pr(a,b);Sab=sum(ab,ZERO);op=[a[1]*a[2],a[2]*a[0],a[0]*a[1]];p2=[op[i]*i_[i] for i in range(3)];aa=pr(a,a)
T=dict(tau=ad(sc(74,o),sc(-100,a)),p=ad(sc(-1,o),sc(3,aa)),s=ad(sc(-5,dd(x)),sc(-11,pr(x,dd(a))),sc(12,dd(b)),sc(-24,pr(a,dd(b)))),dl=-7*Sx)
B=dict(tau=ad(sc(40,o),sc(605,op)),p=ad(sc(-4,o),sc(7,a),p2),s=ad(sc(-9,dd(x)),sc(40,dd(ab)),sc(10,pr(a,dd(x))),sc(26,pr(b,dd(a)))),dl=-51*Sab-12*Sx)
Kd=[(i,j) for i in range(28) for j in range(28) if K[i][j]!=0];Sm=sym_m(red(S));out={}
for name,F in (('triangle',T),('boomerang',B)):
    v=vec(**F)
    for r in C:
        s=red(sum((r[i]*v[i] for i in range(28)),ZERO)); assert s==0 or redbeta0(s)
    Mv=[red(sum((M[i][j]*v[j] for j in range(28) if v[j]!=0),ZERO)) for i in range(28)]
    num=sym_m(red(sum((v[r]*K[r][s]*Mv[s] for r,s in Kd),ZERO)));den=sym_m(red(sum((v[r]*K[r][s]*v[s] for r,s in Kd),ZERO)))
    q=RF(24*num.n*den.d*Sm.d,num.d*den.n*Sm.n);n,dn=[str(c) for c in q.n],[str(c) for c in q.d];out[name]=(n,dn)
    lo,hi=map(float,signs.IV[name]);ev=lambda m:float((lambda w:int(w.p)/int(w.q))(q(fmpq(int(m*10**6),10**6))))
    print(name,'deg',q.n.degree(),q.d.degree(),'max on 3000-pt grid %.5f'%max(ev(lo+(hi-lo)*k/3000) for k in range(3001)))
    for mu in (Fr(4),Fr(405,100),Fr(407,100)): print('  ',signs.certify(name,n,dn,mu),flush=True)
json.dump(out,open('simpleq.json','w'))
