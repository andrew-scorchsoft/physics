"""(i) spinor/colour Fierz, (ii) SWY sigma structure and sign bookkeeping, (iii) zero-momentum PCO dependence."""
import numpy as np
from mpmath import mp,mpf,quad,ellipk,ellipe,pi,nstr
rng=np.random.default_rng(1)
s=[np.array([[0,1],[1,0]],complex),np.array([[0,-1j],[1j,0]]),np.array([[1,0],[0,-1]],complex)]
for k in (1,2,3,5):
    w=rng.normal(size=(k,2))+1j*rng.normal(size=(k,2)); wb=w.conj()
    M=np.einsum('ia,ja->ij',w,wb)                 # M_i^j = wb^j . w_i
    P=(np.trace(M)**2).real; Q=np.trace(M@M).real
    W=[np.einsum('ia,ab,jb->ij',w,t.T,wb) for t in s]
    TrW2=sum(np.trace(x@x) for x in W).real; TrW_2=sum(np.trace(x)**2 for x in W).real
    # ordered combination P + (Q exch) : exchange (1/2)Q , contact (P-Q)
    print("k=%d Tr W^cW^c-(2P-Q)=%.1e  (TrW^c)^2-(2Q-P)=%.1e | [Q/2+(P-Q)]*2/TrW2=%.12f  alt sign [Q/2-(P-Q)]*2=%.3f (TrW2=%.3f)"
      %(k,TrW2-(2*P-Q),TrW_2-(2*Q-P),2*(Q/2+P-Q)/TrW2,2*(Q/2-P+Q),TrW2))
print("k=2, w=identity: 2P-Q =",2*4-2," wrong-sign 3Q-2P =",3*2-2*4," (negative: unbounded below)")
e=np.array([[0,1],[-1,0]],complex)           # eps^{12}=eps_{12}=+1 undotted ; dotted eps^{12}=-1
sb=[np.eye(2)]+[-1j*x for x in s]
S=sum(m@e@m.T for m in sb); print("SWY: sigb^mu eps_(undotted) sigb_mu^T = c * eps^(dotted), c =",(S/(-e+1e-30))[0,1].real)
x,y=rng.integers(0,2,4),None
ed=-e; mx=0
for a in range(2):
  for b in range(2):
    for c in range(2):
      for d in range(2): mx=max(mx,abs(ed[a,c]*ed[b,d]-(ed[a,b]*ed[c,d]-ed[a,d]*ed[c,b])))
print("Schouten eps^ac eps^bd = eps^ab eps^cd - eps^ad eps^cb, max violation",mx)
print("""SWY one cyclic order, in units 1/C: exchange -(1/8) a ;
 printed line READ AS  -<V0 V-1 V0 V-1>  : A4=+(1/16)(-4)(a-b)(-1)=+(1/4)(a-b) -> total -(1/8)(2b-a)   [= D5/D9 result]
 printed line READ AS  +<V0 V-1 V0 V-1>  : A4=-(1/4)(a-b)                    -> total -(1/8)(3a-2b)   [wrong sign]""")
mp.dps=30
F=lambda x:(pi/(2*ellipk(x)))**2
Y=lambda x:F(x)*(1-x)/x
print("PCO dependence at zero momentum; vertex region [eps,1], a- and b- coefficients")
for ep in (mpf('.1'),mpf('.01')):
    a13=0-F(ep); b13=F(ep)                 # int F' and -int F'
    a12=1*0-F(ep)/ep; b12=mpf(0)           # int (F/x)' ; F(1)=0
    # vertical segment at x=eps from (1,2) to (1,3): -[Y] , -[F] boundary terms
    print(" eps=%s (1,3): a=%s b=%s | (1,2) bulk: a=%s b=%s ; vertical: a=%s b=%s ; sum a=%s b=%s"%tuple(nstr(z,8) for z in
      (ep,a13,b13,a12,b12,Y(ep),F(ep),a12+Y(ep),b12+F(ep))))
print("  (Y(eps)=F(1-eps)/eps ; the two totals agree identically for every eps: -F/eps+F(1-eps)/eps=-F)")
