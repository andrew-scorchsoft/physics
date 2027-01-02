#!/usr/bin/env python3
"""Pointwise collar transgression against explicit outer states, all phi-charge channels.
   X(u) b_q Phi - [attached co-moving form] = + Q_B( Xi b_q Phi ) + d_q( Xi Phi ),  Xi = xi(u)-xi(y)."""
from collar_geom import *
import numpy as np
def rel(a,b): return abs(a-b)/max(abs(a),abs(b),1e-14)
G0=Geo(); worst={}
def note(k,v,tol=2e-9):
    assert v<tol,(k,v); worst[k]=max(worst.get(k,0),v)
def deriv(f,q,h=.02,n=16):        # Cauchy circle derivative, f holomorphic in q
    w=h*np.exp(2j*np.pi*np.arange(n)/n)
    return sum(f(q+a)/a for a in w)/n
# 0. engine calibration: [Q_B,xi(p)]=X(p), Q_B(cJ)=Q_B(cY_d)=Q_B(cO)=0, X(p)Y(y)->1/4 (ordered V Y W)
# ghost-matched tests for the calibration (Phi has one more c than b_qPhi)
def tests1(ch):
    l=L;R=[(1.,[('R',l[0])])]
    T0,qR={'A':(c(l[1]),-.5),'B':(eta(l[2]),.5)}[ch]
    return [(ch+' bare',mul(T0,R),qR),(ch+' rich',mul(T0,c(l[4]),b(l[3]),xi(l[6],1),eta(l[5]),R),qR),
            (ch+' e',mul(T0,ex(2.,l[6]),ex(-2.,l[7]),R),qR)]
def testC():   # charge 3/2: needs (c,eta)=( 0, 2) minus one c -> add b
    l=L;R=[(1.,[('R',l[0])])]
    return [('C',mul(eta(l[1]),eta(l[2]),b(l[3]),R),1.5),('C rich',mul(eta(l[1]),eta(l[2]),b(l[3]),b(l[4]),c(l[5]),xi(l[6],1),eta(l[7]),R),1.5)]
for G in (G0,Geo(2.3,.3)):
  for e in (1,-1):
    for m in (1,-1):
      for q in (.15,.6,1.):
        v,dv,y,dy,u,x=G.pts(e,m,q); p=.31+.22j
        for nm,T,qR in tests1('A')+tests1('B')+testC():
            lhs=QB(T,mul(Xi(u,p),Phi(v,y,x)),qR)
            rhs=with_op(T,pco(u),Phi(v,y,x),qR)-with_op(T,pco(p),Phi(v,y,x),qR)
            assert abs(rhs)>1e-14
            note('calibration {Q_B,Xi}=X-X',rel(np.squeeze(lhs),np.squeeze(rhs)))
        TC=mul(eta(L[1]),b(L[3]),[(1.,[('R',L[0])])])    # Q_B Phi=0 separately
        ref=np.max(np.abs(with_op(TC,jB(.8*np.exp(1j*np.arange(6))),Phi(v,y,x),1.5)))
        Qz=np.squeeze(QB(TC,Phi(v,y,x),1.5)); assert ref>1e-6 and abs(Qz)<1e-11*ref
        worst['Q_B Phi=0']=max(worst.get('Q_B Phi=0',0),abs(Qz)/ref)
# 1. X(p) Y(y) -> +1/4 at fixed ordering V(z)Y(y)W(x): generic bilocal limit by contour average around y
def around(f,y,h=.03,n=32):
    return sum(f(y+h*np.exp(2j*np.pi*k/n)) for k in range(n))/n
for e in (1,-1):
  for m in (1,-1):
    v,dv,y,dy,u,x=G0.pts(e,m,.8)
    for nm,T,qR in tests('A'):
        T2=mul(b(-1.9-.3j),T)          # V W has one more c than b_q(V W)
        f=lambda p: with_op(T2,pco(p),Phi(v,y,x),qR)
        want=.25*plain(T2,mul(V(v),W(x)),qR)
        note('X Y = +1/4, order V . W',rel(around(f,y),want))
# 2. attached co-moving one-form X(p)b_qPhi + p' dxi(p) Phi, p->y : equals (1/4) z' J(v) c(x)O(x)
for e in (1,-1):
  for m in (1,-1):
    for q in (.2,.7,1.):
      v,dv,y,dy,u,x=G0.pts(e,m,q)
      for ch in 'ABC':
        for nm,T,qR in tests(ch):
          f=lambda p:(with_op(T,pco(p),bPhi(v,dv,y,dy,x),qR)+dy*plain(T,mul(xi(p,1),Phi(v,y,x)),qR))
          got=around(f,y); want=.25*dv*plain(T,mul(J(v),W(x)),qR)
          scale=abs(f(y+.03))+abs(want)
          assert abs(got-want)<2e-10*scale,(nm,got,want); worst['attached form']=max(worst.get('attached form',0),abs(got-want)/scale)
          if ch!='A': assert want==0
# 2b. the true seam contour: dw/(2 pi i w) average of X(g(w)) or xi(g(w)) on |w|=sqrt q (and |w|=1) collapses to u
for e in (1,-1):
  for m in (1,-1):
    for q in (.1,1.):
      v,dv,y,dy,u,x=G0.pts(e,m,q)
      for rad in (q**.5,1.):
        ps=[G0.g(e,rad*np.exp(2j*np.pi*(k+.5)/96)) for k in range(96)]
        for ch in 'ABC':
          nm,T,qR=tests(ch)[1]
          f=lambda p:with_op(T,pco(p),bPhi(v,dv,y,dy,x),qR); note('X0 seam contour = X(u)',abs(sum(map(f,ps))/96-f(u))/max(map(abs,map(f,ps))),1e-10)
        h=lambda p:plain(T,mul(Xi(p,y),bPhi(v,dv,y,dy,x)),qR); T,qR=mul(eta(L[1]),eta(L[2]),c(L[4]),[(1.,[('R',L[0])])]),1.5
        note('xi seam contour = xi(u)',rel(sum(map(h,ps))/96,h(u)))
# 3. the transgression itself, every channel, both collars, both images
count=0; sizes={}
for G in (G0,Geo(2.3,.3),Geo(4.,.5)):
  for e in (1,-1):
    for m in (1,-1):
      for q in (.05,.35,.7,1.):
        v,dv,y,dy,u,x=G.pts(e,m,q)
        XPhi=lambda q_:mul(Xi(u,G.pts(e,m,q_)[2]),Phi(G.pts(e,m,q_)[0],G.pts(e,m,q_)[2],x))
        for ch in 'ABC':
          for sh,turn in ((0,1),(.1-.07j,np.exp(.9j))):
            for nm,T,qR in tests(ch,sh,turn):
              seam=with_op(T,pco(u),bPhi(v,dv,y,dy,x),qR)
              att=.25*dv*plain(T,mul(J(v),W(x)),qR)
              Q=np.squeeze(QB(T,mul(Xi(u,y),bPhi(v,dv,y,dy,x)),qR))
              D=deriv(lambda q_:plain(T,XPhi(q_),qR),q,h=.02 if q>.1 else .01)
              S=abs(seam)+abs(att)+abs(Q)+abs(D)
              assert S>0
              r=abs(seam-att-Q-D)/S; assert r<1e-9,(nm,e,m,q,seam-att,Q,D)
              worst['transgression '+ch]=max(worst.get('transgression '+ch,0),r)
              # the opposite sign of Q_B, or of the endpoint term, fails
              if abs(Q)>1e-3*S: assert abs(seam-att+Q-D)/S>1e-4
              if ch=='C' and abs(D)>1e-3*S: assert abs(seam-att-Q+D)/S>1e-4
              if ch!='C': assert D==0
              count+=1
# 4. closedness of the multi-form in (q,p): d_q<dxi(p)Phi> - d_p<X(p)b_qPhi> = -<Q_B(dxi(p) b_qPhi)>
for e in (1,-1):
  for m in (1,-1):
    q=.6; p0=.05+.3j if m==1 else .05-.28j
    for ch in 'ABC':
      for nm,T,qR in tests(ch):
        v,dv,y,dy,u,x=G0.pts(e,m,q)
        def F(q_): P=G0.pts(e,m,q_); return plain(T,mul(xi(p0,1),Phi(P[0],P[2],x)),qR)
        a=deriv(F,q); b_=deriv(lambda p:with_op(T,pco(p),bPhi(v,dv,y,dy,x),qR),p0)
        Q=np.squeeze(QB(T,mul(xi(p0,1),bPhi(v,dv,y,dy,x)),qR))
        S=abs(a)+abs(b_)+abs(Q); assert S>0
        r=abs(a-b_+Q)/S; assert r<1e-9,(nm,a,b_,Q); worst['d Omega = -Q_B, (q,p) plane']=max(worst.get('d Omega = -Q_B, (q,p) plane',0),r)
for k,v in worst.items(): print(f'PASS {k}: worst relative defect {v:.1e}')
print(count,'transgression instances'); print('ALL PASS')
