"""The sign demanded by the antibracket, from the D502 BV engine, and the closure test that fixes it without mentioning U."""
import os,sys,json
here=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,os.path.join(here,'..','..','d502'))
from bv import *
from s0 import T,makeS0
S0=makeS0(1); assert not bracket(S0,S0)
rat=lambda c: c-P if c>P//2 else c
def coef(x,*ns):
    """coefficient of the monomial written in the literal order ns"""
    y=one
    for n in ns: y=mul(y,V(*n))
    (k,c),=y.items(); return rat(x.get(k,0)*pow(c,P-2,P)%P)
c,cs,ws,w,wb=('c',),('*','c'),('*','w',0),('w',0),('wb',1)
g,mb,wbs,mbs=('g',1,0),('mub',0),('*','wb',1),('*','mub',0)
# 1. leading cubics of the D502 action and what (S0,S0)=0 says about them
print('1. S0: w* c w',coef(S0,ws,c,w),' wbar* c wbar',coef(S0,wbs,c,wb),' mubar* c mubar',coef(S0,mbs,c,mb),' wbar* g mubar',coef(S0,wbs,g,mb))
m3=lambda *n: prod(*[V(*k) for k in n])
def lead(aw,awb,amb,b): 
    x={}
    for k,t_ in ((aw,m3(ws,c,w)),(awb,m3(wbs,c,wb)),(amb,m3(mbs,c,mb)),(b,m3(wbs,g,mb))): x=add_(x,t_,k)
    return x
assert not bracket(lead(1,-1,1,1),lead(1,-1,1,1)) and bracket(lead(1,-1,-1,1),lead(1,-1,-1,1))
print('   covariance of wbar* g mubar forces a(mubar*) = -a(wbar*) PASS')
# 2. rows of (S0,U), U = c* c w wbar (one component) and the SU(2) invariant one
u1=m3(cs,c,w,wb); u2=mul(mul(V(*cs),V('c')),add_(m3(('w',0),('wb',1)),m3(('w',1),('wb',0)),-1))
for nm,U in (('component',u1),('invariant',u2)):
    R=bracket(S0,U); aw,b=coef(S0,ws,c,w),coef(S0,wbs,g,mb)
    rX=coef(R,ws,c,w,w,wb)*aw; rA=coef(R,g,c,cs,mb,w)*b; rA2=coef(R,g,mb,c,cs,w)*b
    print(f'2. (S0,U) {nm}: r_X[w* c w w wbar]={rX}  r_A[g c c* mubar w]={rA}  r_A[g mubar c c* w]={rA2}'); assert rX*rA==-1 and rX*rA2==1
    assert not bracket(S0,R)
# 3. no U: the two rows meet on the monomial w* g c mubar w w of (S4,S6) (the corner D<-{w*,w}, Wbar<-{Lambda,mu}).
#    A further antifield-squared row la* g c w* w could also feed it; it is absent from (S0,U) and has a different node pair.
SX=m3(ws,c,w,w,wb); SA=m3(g,c,cs,mb,w); S4=lead(1,-1,1,1)
def clash(x,y): return bracket(S4,add_(scal(SX,x%P),SA,y))
mon=m3(ws,g,c,mb,w,w)
k=next(iter(mon)); vals={(x,y):rat(clash(x,y).get(k,0)) for x in(1,) for y in (1,-1)}
print('3. (S4, r_X X + r_A A) on w* g c mubar w w :',vals); assert vals[(1,-1)]==0 and vals[(1,1)]!=0
# 4. the worldsheet numbers
f=os.path.join(here,'rows.json')
if os.path.exists(f):
    r=json.load(open(f)); print('4. worldsheet rows.json:',r); assert r['rX']*r['rA']==-1 and rat(clash(r['rX'],r['rA']).get(k,0))==0
    print('   worldsheet sign = antibracket sign PASS (r_X=-U, r_A=+U is the MSV bracket with its overall -g_s)')
