"""Identify classes: polarisations of the quartic multiplet invariant I(c,chi,lam,D); response of each class."""
from eng import *
import pickle,sys
sys.path.insert(0,'../a2'); from resp import response
from math import sqrt,pi
GR=basis.GR
out,ev,od=pickle.load(open('A.pkl','rb')); B,D=out[12]
only=lambda s:all(n==0 or g in('p','q','C','F','y') for g,n in zip(GR,s))
for W2 in (4,8,12):
    b={k:[i for i,(s,p) in enumerate(invariants(W2,k)) if only(s)] for k in (0,-1)}
    I0=[p for s,p in invariants(W2,0) if only(s)]; r=rk([d(p) for p in I0]); print('source-only weight',W2//2,'dim',len(I0),'closed gh0',len(I0)-r)
K=kernel_full([d(p) for p in I0]); 
print('closed source invariants:')
for v in K:
    p=comb(v,I0); print('  #',len(p),{' '.join(x.rstrip('0123456789') for x in nm(m)) for m in p})
# chain map V3 -> a V' + b V3:  C->a c+bC, phi->a x+b p, psi->a l+b q, F-> a(ML-F)+bF
inv={}
fw={VID[f'F{a}{b}']:add(ac.M[a,b],ac.L[a,b],sc(-1,ac.F[a,b])) for a,b in((0,0),(0,1),(1,1))}
print('delta(ML-F)=0 on shell:',[len(d(p)) for p in fw.values()])
lam=[1,-1,2,3,-2]
def image(p,a):
    M={}
    for v,w in SUB.items():
        (k,i)=next(iter(w)); wid=('e',k[0]) if k else ('o',i[0])
        M[wid]=add(w,sc(a,{((v[1],),()):1} if v[0]=='e' else {((),(v[1],)):1}))
    for v,w in fw.items(): M[v]=add({((v[1],),()):1},sc(a,w))
    return subst(p,M)
ims=[]
for v in K:
    p=comb(v,I0)
    for a in lam: ims.append(image(p,a))
nc=[len(d(p)) for p in ims]; print('closed on the nose?',nc)
if not any(nc):
    r0=rk(D[-1]); print('rank of polarised classes mod exact',rk(D[-1]+ims)-r0,' (H0=2)')
    print('without the undeformed source part a=0:',[rk(D[-1]+[comb(v,I0)])-r0 for v in K])
new=pickle.load(open('newcls.pkl','rb'))
for k,p in enumerate(new):
    O0={m:c for m,c in p.items() if not any(x=='c' for x in nm(m))}
    f=lambda r:[round(float(o)+float(e)*sqrt(pi/2),6) for o,e,dv in r]
    print('class',k,'O0 response orders f^0,2,4,6',f(response(O0,3)),[ (str(o),str(e),dv) for o,e,dv in response(O0,3)],' with b-slice flux',f(response(p,3)))

r=response(new[1],3); assert r[2][0]==Fraction(3,8) and not any('c'==x for m in new[1] for x in nm(m))
z0=response(sc(-1,V('g')),3); print('class 1, F^4 response relative to leading F^4:',float(r[2][0])/(float(z0[2][1])*sqrt(pi/2)),'leading',z0[2])
