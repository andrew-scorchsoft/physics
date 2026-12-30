"""Certificate (a): explicit trial fluctuation on each component, constant integer coefficients; exact Rayleigh quotient in Q(m)."""
from gram import *
from flint import arb,ctx as fctx
fctx.prec=300
pr=lambda u,v:[u[i]*v[i] for i in range(3)]
def sc(c,v): return [c*t for t in v]
def ad(*l): return [red(sum((t[i] for t in l),ZERO)) for i in range(3)]
Sx=x[0]+x[1]+x[2]; ab=[a[i]*b[i] for i in range(3)]; Sab=sum(ab,ZERO)
op=[a[1]*a[2],a[2]*a[0],a[0]*a[1]]           # e3/a_i
pii=[a[1]*a[2]*i_[0],a[2]*a[0]*i_[1],a[0]*a[1]*i_[2]]  # e3/a_i^2
T=dict(tau=ad(sc(7800,o),sc(-11000,a)),p=ad(sc(-250,o),sc(470,a),sc(69,pii)),
       s=ad(sc(-390,dd(x)),sc(1600,dd(ab)),sc(-120,pr(x,dd(a)))),dl=-650*Sx)
B=dict(tau=ad(sc(3500,o),sc(62000,op)),p=ad(sc(-360,o),sc(620,a),sc(77,pii)),
       s=ad(sc(-890,dd(x)),sc(4000,dd(ab)),sc(970,pr(a,dd(x))),sc(2600,pr(b,dd(a)))),dl=-6500*Sab-1400*Sx)
rt=2*arb(31).sqrt(); IV={'triangle':(18+rt,arb(68)),'boomerang':(arb(2),18-rt)}
def rr(p,iv):
    o_=[]
    for z,mu in p.complex_roots():
        if z.imag.contains(0) and not(z.real<iv[0]) and not (z.real>iv[1]): o_.append((z.real.str(10),mu))
    return o_
def add(r,s): return RF(r.n*s.d+s.n*r.d,r.d*s.d)
def mul(r,s): return RF(r.n*s.n,r.d*s.d)
Kd=[(i,j) for i in range(28) for j in range(28) if K[i][j]!=0]
Sm=sym_m(red(S))
res={}
for name,F,mu,sample in (('triangle',T,fmpq(41,10),fmpq(50)),('boomerang',B,fmpq(42,10),fmpq(4))):
    v=vec(**F)
    for r in C:
        s=red(sum((r[i]*v[i] for i in range(28)),ZERO)); assert s==0 or redbeta0(s)
    Mv=[red(sum((M[i][j]*v[j] for j in range(28) if v[j]!=0),ZERO)) for i in range(28)]
    num=sym_m(red(sum((v[r]*K[r][s]*Mv[s] for r,s in Kd),ZERO)))
    den=sym_m(red(sum((v[r]*K[r][s]*v[s] for r,s in Kd),ZERO)))
    # want num*24/S + mu*den <0  <=> num+mu*S/24*den<0
    t=add(num,mul(mul(den,Sm),RF(fmpq_poly([mu/24]))))
    iv=IV[name]
    print(name,'mu=',mu)
    print('  <v,Vv>+mu S/24 <v,Kv>: value at m=%s: %s ; zeros in interval:'%(sample,float(int(t(sample).p)/int(t(sample).q))),rr(t.n,iv),' poles:',rr(t.d,iv),'degrees',t.n.degree(),t.d.degree())
    print('  <v,Kv>: value',float(int(den(sample).p)/int(den(sample).q)),'zeros',rr(den.n,iv),'poles',rr(den.d,iv))
    q=RF(24*num.n*den.d*Sm.d,num.d*den.n*Sm.n); res[name]=([str(c) for c in q.n],[str(c) for c in q.d])
    lo,hi=float(iv[0]),float(iv[1])
    print('  quotient m^2L^2 at 7 points:',[round(float(int(w.p)/int(w.q)),6) for w in (q(fmpq(int((lo+(hi-lo)*k/6)*10**6),10**6)) for k in range(7))],'degree',q.n.degree(),q.d.degree())
pickle.dump(res,open('trialq.pkl','wb'))
