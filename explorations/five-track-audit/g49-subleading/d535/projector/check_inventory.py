#!/usr/bin/env python3
"""Exact census of absolute L0=0 states at every lower neck and of the b-less (no b0) node pairs they allow."""
from fractions import Fraction as Q
from states import *
hphi=lambda q:-Q(q)**2/2-Q(q)
# --- explicit vertex operators: (name, sum of free weights, ghost number, picture)
def op(c=(),b=(),xi=(),eta=(),q=0,h=0):
    """c,b,xi,eta: derivative orders"""
    assert all(len(set(s))==len(s) for s in(c,b,xi,eta))
    w=sum(k-1 for k in c)+sum(k+2 for k in b)+sum(k for k in xi)+sum(k+1 for k in eta)+hphi(q)+h
    return w,len(c)-len(b)+len(eta)-len(xi),len(xi)-len(eta)+Q(q)
half=Q(1,2)
NS={'Y':op(c=(0,),xi=(1,),q=-2),'V':op(c=(0,),q=-1,h=half),'C':op(c=(0,),eta=(0,))}
NSc={'c0Y':op(c=(0,1),xi=(1,),q=-2),'c0V':op(c=(0,1),q=-1,h=half),'D=c0C':op(c=(0,1),eta=(0,))}
for d in(NS,NSc): assert all(v[0]==0 and v[2]==-1 for v in d.values())
assert [v[1] for v in NS.values()]==[0,1,2] and [v[1] for v in NSc.values()]==[1,2,3]
# oscillator count, pure NS, picture -1: vacuum c_1 e^{-phi}, L0=-1/2, ghost 1. Level 1/2 is a single r=1/2 quantum (GSO-odd).
rel={0:1,1:10,2:1}                                    # beta_{-1/2}, psi_{-1/2}^M, gamma_{-1/2}
absNS={g:rel.get(g,0)+rel.get(g-1,0) for g in range(-3,7)}
assert absNS[0]==1 and absNS[3]==1 and absNS[-1]==absNS[4]==0
# mixed NS: L0=0 is the twisted vacuum itself: W (gh1), c0W (gh2)
assert op(c=(0,),q=-1,h=half)[:2]==(0,1) and op(c=(0,1),q=-1,h=half)[:2]==(0,2)
# Ramond (matter 5/8, pure or mixed): tilde tower t_p picture -3/2, canonical tower g_p picture -1/2
h58=Q(5,8); N=6; til={};can={}
for p in range(N):
    for c0 in(0,1):
        c=(0,1)[:1+c0]
        w,g,P=op(c=c,xi=tuple(range(1,p+1)),q=-Q(3,2)-p,h=h58); assert w==0 and P==-Q(3,2) and g==1-p+c0; til.setdefault(g,[]).append((p,c0))
        w,g,P=op(c=c,eta=tuple(range(p)),q=-half+p,h=h58); assert w==0 and P==-half and g==1+p+c0; can.setdefault(g,[]).append((p,c0))
assert min(can)==1 and max(til)==2
# X0 on tilde ground: only the three X branches; leading power of every branch -> only t_0,t_1 (with c0) survive (D474)
def maxpow(p,c0):
    """smallest exponent of z in X(z) t_p(0) for (matter, c dxi, +2) branches; constant term possible iff <=0"""
    k=Q(3,2)+p
    m=k-Q(1,2)
    n=k*0+(2 if c0 else 1)                             # c(z) dxi(z) hits c dc (dxi..d^p xi): zero of order >=, no poles
    n+=p
    t=2*k-(2 if c0 else 1)-((p+1) if p else 0)-1       # e^{2phi}; b pole; eta pole; one derivative
    return m,n,t
img=[(p,c0) for p in range(N) for c0 in(0,1) if min(maxpow(p,c0))<=0]
assert img==[(0,1),(1,1)]
imgs={(2,):'t_0 -> c eta e^{phi/2}S (gh2, mu^* type)',(1,):'t_1 -> c e^{-phi/2}S (gh1, mu type)'}
XP0={1,2}                                              # ghost numbers on the canonical ends of X0P0 (sum 3, no b0)
print('L0=0: pure NS absolute ghost:dim',{g:n for g,n in absNS.items() if n},'; R canonical gh>=1, tilde gh<=2; X0P0 images gh 1,2')
# ---- node pairs for the b-less boundary of L4[Q_B X0H]; gh(X0H)=-1, each side is a cubic: ghosts sum to 3
gh={'D':3,'Y':0,'H':-1,'mu':1}; rows=[]
for word,neck,(s1,s2),typ in((1,'left NS',(('D','Y'),('H','mu')),'NS'),(1,'right R',(('Y','H'),('D','mu')),'R'),
                             (2,'left NS',(('D','Y'),('H','mu')),'NS'),(2,'right R',(('D','H'),('Y','mu')),'R')):
    g1=3-sum(gh[k] for k in s1); g2=3-sum(gh[k] for k in s2); assert g1+g2==3
    ok=(absNS[g1]*absNS[g2]>0) if typ=='NS' else (g1 in XP0 and g2 in XP0)
    rows.append(ok); print(f'word{word} {neck:8s} {s1}|{s2}: node ghosts {g1}|{g2}  ->','ALLOWED' if ok else 'absent')
assert rows==[True,False,True,True]
# ---- consistency: with b0 (ordinary propagation, sum 2) the R necks of the ghost-0 source are empty, NS keeps Y|C
assert absNS[0] and rel.get(2)   # Y | C
# ---- X0 P0 K_v = 0: the lower one-form of lambda^{L0}K_v vanishes linearly as lambda->0
al=3;rho=RDT(1)/6;tA=RDT(1)/6
def KvF(lam,word,part,t,ph):
    ga,a,aD,y,p=geo(CDT(t),part,word,ph); f,df,vf=maps(ga); tot=0
    g=lambda w:tA+w/9/(1-tA*w); dg=lambda w:1/RDT(9)/(1-tA*w)**2; q=RDT(.6); x=-tA*lam;u=tA
    for s in(1,-1):
        z,Y=g(s*1j*rho*q)*lam,g(-s*1j*rho*q)*lam; dz,dY=s*1j*rho*dg(s*1j*rho*q)*lam,-s*1j*rho*dg(-s*1j*rho*q)*lam
        Xi=('Xi',f(u*lam),f(Y)); W=[('c',f(x),'',vf(x)),('O',f(x))]; Yd=[('dx',f(Y)),('m2',f(Y))]
        src=[(s*dz*df(z),[],[Xi,('J',f(z)),('c',f(Y),'',vf(Y))]+Yd+W),(s*dY*df(Y),[],[Xi,('c',f(z),'',vf(z)),('J',f(z))]+Yd+W)]
        for w in circle(.6,24): tot=tot-corr(src,[('X',f(w),vf(w)),('X',p.v,p.d)],y.v,1,aD.d/aD.v,y.d)/24
    return complex(tot)
for word in(1,2):
    v=[KvF(RDT(l),word,'C',.4,1) for l in(1,.1,.01)]; print('lambda^L0 K_v lower form, lambda=1,.1,.01, word',word,v)
    assert abs(v[2])<2e-2*abs(v[0]) and abs(v[2]/v[1])<.2
print('ALL PASS')
