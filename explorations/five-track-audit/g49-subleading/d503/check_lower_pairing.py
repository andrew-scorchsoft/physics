#!/usr/bin/env python3
"""Lower functionals paired with A=X0 K (three open) and with Q_B A (four open, ghost-only)."""
import sympy as S, mpmath as m, itertools
from sympy import Rational as R
def ok(c,msg):
    if not c: raise SystemExit('FAIL '+msg)
    print('PASS',msg)
# ---- grade: three-open lower disk [A_R(0),X,Z], massless externals only
wt={'W':1,'Wb':1,'mu':R(3,2),'mub':R(3,2),'chi':1,'a':1,'lam':R(3,2),'xi1':2,'Y(c)':0}
gh={'W':1,'Wb':1,'mu':1,'mub':1,'chi':1,'a':1,'lam':1,'xi1':1,'Y(c)':0}
sec={'W':'N','Wb':'N','mu':'R','mub':'R','chi':'N','a':'N','lam':'R','xi1':'N','Y(c)':'N'}
mixed={'W','Wb','mu','mub'}
st=[(k,wt[k],gh[k],sec[k],k in mixed) for k in wt]+[(k+'*',4-wt[k],3-gh[k],sec[k],k in mixed) for k in wt]
found=[]
for u,v in itertools.combinations_with_replacement(st,2):
    if u[2]+v[2]!=3 or (u[3]+v[3]).count('R')!=1 or u[4]+v[4]!=1: continue
    found.append((-R(1,2)+1+u[1]+v[1],u[0],v[0]))
found.sort(key=str); print(found)
ok(max(f[0] for f in found)<=5 and all('Y' not in f[1]+f[2] for f in found),'[Lambda,W]-R-[three-open massless]: total weight <=5 (relative <=1), no raw gauge ghost c or c*')
ok(-R(1,2)+0+4+R(3,2)+1==6,'gamma c c* mubar W has total weight 6, i.e. relative weight 2; needs the four-open lower disk')

# ---- three-open value  <X(0)J(z)O(x) cV(r) c eta(p)>
def L3(z,x,r,p,s=0): return (s-r)*(s-p)*(r-p)/(p-s)**2/((z-x)*(z-r)*(x-r))
z,x,r,p,s,A,a,y,s2,bp=S.symbols('z x r p s A a y s2 bp')
aa,bb,cc_,dd=S.Integer(2),S.Integer(1),S.Integer(3),S.Integer(2)
M=lambda t:(aa*t+bb)/(cc_*t+dd); J=lambda t:1/(cc_*t+dd)**2
ok(S.simplify(L3(M(z),M(x),M(r),M(p),M(s))*J(z)*J(x)-L3(z,x,r,p,s))==0,'three-open pairing is SL2 covariant')
m.mp.dps=25
def MR(al,Rr,sg):
    t=1/(2*m.mpf(al)); rr=2*al*sg; pp=-rr
    inner=lambda ze,X: m.quad(lambda xx:L3(ze+xx,xx,rr,pp),[0,X])
    f=lambda th,X:(1j*Rr*m.expj(th))*inner(Rr*m.expj(th),X)
    return (m.quad(lambda th:f(th,-t),[-m.pi/2,m.pi/2])+m.quad(lambda th:f(th,t),[m.pi/2,3*m.pi/2]))/(2j*m.pi)
v1=MR(3,m.mpf(2)/5,1); v2=MR(3,m.mpf(4)/5,1)
print('   K pairing relative to unit-normalised gamma mu->W, alpha=3: R=2/5',m.nstr(v1,15),' R=4/5',m.nstr(v2,15))
ok(abs(v1-v2)>1e-5,'upper-source pairing alone depends on the arbitrary filling section R (not an observable)')
# leading level-2 prediction -(1/4 pieces): M11=-4iR t0
# ---- four-open ghost-only integrand
def cdet(bs,cs):
    t=S.symbols('t')
    Mx=[[S.factorial(d)/(b-q)**(1+d) for q,d in cs] for b in bs]
    Mx+=[[S.diff(t**k,t,d).subs(t,q) for q,d in cs] for k in range(3)]
    return S.Matrix(Mx).det()
cols=[(x,0),(y,0),(p,0),(p,1),(r,0)]
def descent(pt,k):
    """contour int (b'-pt)^k b'(b') around pt: the b' row collapses to a unit entry on d^k c(pt)"""
    t=S.symbols('t')
    Mx=[[1 if (q==pt and d==k) else 0 for q,d in cols],[S.factorial(d)/(a-q)**(1+d) for q,d in cols]]
    Mx+=[[S.diff(t**n,t,d).subs(t,q) for q,d in cols] for n in range(3)]
    return S.factor(S.Matrix(Mx).det(method='berkowitz'))
E=(1/(A-s2)-1/(A-y))*1/(p-y)**2-(1/(p-s2)-1/(p-y))*1/(A-y)**2
Pa=(a-z)*(a-x)**2*(a-y)**4*(a-r)
Pr=1/((z-y)*(x-y)**2*(y-r))*1/((z-x)*(z-r)*(x-r))
def I4(C):
    F=C*E*Pa
    return -(2*S.diff(F,A)+S.diff(F,a)).subs(A,a)/4*Pr
D={'y':S.factor(descent(y,0)),'p':S.factor(descent(p,0)),'r':S.factor(descent(r,0)),'rho':S.factor(descent(p,1)),'x':S.factor(descent(x,0))}
for n,e in D.items(): print('   C_'+n,'=',e)
I={n:I4(e) for n,e in D.items()}
pts=[dict(zip((z,x,y,p,r,a,s2),map(S.Rational,v))) for v in((1,0,7,-11,-5,3,9),('1/3','-1/7',6,'-27/4','-16/3','1/5','13/2'))]
ev=lambda n,d:S.nsimplify(I[n].subs(d))
for d in pts:
    md={k:M(v) for k,v in d.items()}
    ok(ev('y',md)*J(d[z])*J(d[y])==ev('y',d)!=0,'I_y SL2 covariant, weight one in (z,y), zero elsewhere')
    ok(ev('r',md)*J(d[z])*J(d[r])==ev('r',d)!=0,'I_r SL2 covariant')
    ok(ev('rho',md)*J(d[z])==ev('rho',d)!=0,'I_rho SL2 covariant')
    ok(sum(ev(n,d) for n in 'xypr')==0,'sum of the four translation descents vanishes')
ok(all(S.simplify(ev(n,{**pts[0],s2:pts[0][y]}))==0 for n in D),'attached second PCO (s2=y) gives zero vertical integrand')
# ---- cell-2 frame
al,q=S.symbols('alpha q',positive=True); w=S.symbols('w')
h=2*al*(w-2*al)/(3*w+2*al)
pq=S.factor(h.subs(w,-q/(2*al))); rq=S.factor(h.subs(w,q/(2*al)))
rho=S.factor(S.diff(h,w).subs(w,-q/(2*al))*q/(4*al**2)*4)
print('   order (A,Y,Y*,mub): y=2alpha, p(q)=',pq,' r(q)=',rq,' rho_p=',rho)
ok(S.limit(pq,q,0)==-2*al and S.limit(rq,q,0)==-2*al,'both lower punctures shrink to the node at q->0')
print('ALL PASS')
