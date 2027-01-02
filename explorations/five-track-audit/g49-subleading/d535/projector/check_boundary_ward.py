#!/usr/bin/env python3
"""Absolute fixture for the b-less boundary rule.  For b0-nonclosed chi:
 (a) engine one-form on J O = D531 eq (1), including sign;  (b) xi joins likewise;  (c) bad GG sign/X-X poles;
 (d) pointwise F[Q chi]=+d/dt Z[chi];  (e) INTEGRATED  L4[Q chi] = Z_R(0)-Z_L(0), both words, all parts and joins."""
import wick
from states import *
rng=np.random.default_rng(5); cz=lambda:CDT(complex(*rng.normal(size=2)))
# (a)
for _ in range(3):
    a,p,y,z,x,dy,dD,dp,da=[cz() for _ in range(9)]
    e=-expand([('X',a,da),('X',p,dp),Dtok(dD),Ytok(y,dy),[('J',z),('O',x)],MU],1)
    g=D531.terms(a,p,x,z,y,y,dy,dD,dp)+D531.terms(p,a,x,z,y,y,dy,dD,da)
    B=4*((p-z)+(a-z))*(a-x)*(p-x)+(p-z)*(a-x)**2+(a-z)*(p-x)**2
    g-=(dy-y*dD)*(a-y)**2*(p-y)**2*B/(4*y*y*(a-p)**4)
    assert abs(e/(-g/((x-z)*(x-y)**2*(z-y)))-1)<1e-14
    # (b) D531 vertical: Xi(p) part with dp=1, used as difference
    pr=cz(); J=expand([[('Xi',p,pr)],('X',a,None),Dtok(None),Ytok(y,None),[('J',z),('O',x)],MU])
    v=lambda q:-D531.terms(a,q,x,z,y,y,0,0,1,True)/((x-z)*(x-y)**2*(z-y))
    assert abs(-J/(v(p)-v(pr))-1)<1e-13
print('engine one-form and xi joins = D531 eq (1) and its endpoint primitive, sign +1: PASS')
# X.Y -> +1/4 with other operators present
y,z,x,w1,w2,cc=[cz() for _ in range(6)]
ins=[('Xi',w1,w2),('J',z),('O',x)]
bare=expand([Dtok(None),ins,MU])
sew=expand([('X',y+CDT(1e-6),None),Dtok(None),Ytok(y,None),ins,MU])
assert abs(sew/bare-.25)<1e-4; print('X Y -> +1/4 : PASS')
# X(a)X(p) OPE: no cubic/quartic pole only for the GG sign used
P0,st=cz(),[('J',z),('O',x),('b',w1)]
def xx(e): return expand([('X',P0+CDT(e),None),('X',P0,None),Dtok(None),Ytok(y,None),st,MU])
r=abs(xx(1e-3)/xx(1e-2)); wick.GGSIGN=1; rb=abs(xx(1e-3)/xx(1e-2)); wick.GGSIGN=-1
assert r<200 and rb>5e3; print('X X poles at most double (ratio %.1f); opposite GG sign gives quartic pole (ratio %.1e): PASS'%(r,rb))
# (d)
LOC=[CDT(v) for v in(.15+.02j,-.07+.11j,.3+.2j,.1-.25j,-.166)]; WA=.6+.5j
for make in(chiW,chiV):
    c=lambda f,df,vf:make(f,df,vf,LOC)[0]; q=lambda f,df,vf:make(f,df,vf,LOC)[1]
    for part,t,ph in(('L',.013,1),('C',.37,2),('R',.017,np.exp(1j))):
        for word in(1,2):
            h=1e-5; d=(zero_form(c,CDT(t+h),part,word,ph,WA)-zero_form(c,CDT(t-h),part,word,ph,WA))/RDT(2*h)
            assert abs(one_form(q,CDT(t),part,word,ph,WA)/d-1)<3e-6
print('pointwise F[Q chi]=+d_t Z[chi], two test states, all parts, both words: PASS')
# (e)
r0=RDT(1)/36; t0=4*r0/(1+r0)**2
def L4Q(make,word,n,N):
    c=lambda f,df,vf:make(f,df,vf,LOC)[0]; q=lambda f,df,vf:make(f,df,vf,LOC)[1]
    def mean(fn,t,part):
        if part=='R':   # sewing circle |w|=sqrt(q) (D531 ALT), measure dw/w, PCO velocity included
            return np.mean(fn(t,part,np.exp(2j*np.pi*(np.arange(N)+.37)/N).astype(CDT)[:,None]),axis=0)
        k=range(3) if part=='L' else range(4); return sum(fn(t,part,p) for p in k)/len(k)
    val={}
    F=lambda t,part,p:one_form(q,t,part,word,p,WA); Z=lambda t,part,p:zero_form(c,t,part,word,p,WA)
    for part,lo,hi,s in(('L',0,r0,1),('C',t0,1-t0,1),('R',0,r0,-1)):
        t,w=gauss(lo,hi,n); f=mean(F,t[None,:].astype(CDT),part); val[part]=s*complex(np.sum(w*f))
    pref=CDT(.37+.9j)     # arbitrary common reference; drops out of each join
    Jn=lambda t,part,p:xi_join(q,t,part,word,p,WA,pref)
    T=lambda v:np.array([[v]],dtype=CDT)
    sc=lambda a:complex(np.ravel(a)[0])
    val['jL']=sc(mean(Jn,T(t0),'C'))-sc(mean(Jn,T(r0),'L')); val['jR']=sc(mean(Jn,T(r0),'R'))-sc(mean(Jn,T(1-t0),'C'))
    eps=RDT(1e-9); zL=sc(mean(Z,T(eps),'L')); zR=sc(mean(Z,T(eps),'R'))
    return val,sum(val.values()),zL,zR
D531.ALT=True
for make in(chiW,chiV):
  for word in(1,2):
    a=L4Q(make,word,16,40); b=L4Q(make,word,24,64)
    print(make.__name__,'word',word,{k:complex(np.round(v,9)) for k,v in b[0].items()})
    print('   L4[Q chi]=',b[1],'  Z_R-Z_L=',b[3]-b[2],'  (Z_L,Z_R)=',b[2],b[3],' resolution shift',abs(a[1]-b[1]))
    assert abs(b[1]-(b[3]-b[2]))<2e-6*abs(b[2])+1e-9
print('INTEGRATED  L4[Q chi] = Z_R(0)-Z_L(0): PASS')
