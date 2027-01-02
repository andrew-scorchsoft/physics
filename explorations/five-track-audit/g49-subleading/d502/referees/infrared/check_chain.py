"""Massless 3-3 complex (10D SYM reduced to 4 momenta) with constant rank-one dotted ghost.
States C | A_m,B | A*_m,B* | C* ; lam(16) | lam*(16).  Q, h=b0/L0, m=[Lambda;.] built explicitly.
Checks Q^2=0, {Q,h}=1 at p!=0, [Q,m]=0, chain h(mh)^n terminates, and its scaling with |p|."""
import numpy as np, itertools, sys
sx=np.array([[0,1],[1,0]],complex); sy=np.array([[0,-1j],[1j,0]]); sz=np.diag([1,-1]).astype(complex); I=np.eye(2)
def kron(*a):
    r=np.eye(1)
    for x in a: r=np.kron(r,x)
    return r
G=[]
for i in range(5):
    for s_ in (sx,sy): G.append(kron(*([sz]*i+[s_]+[I]*(4-i))))
ch=kron(*[sz]*5)
# charge conjugation: C G C^-1 = +-G^T
C=np.eye(32,dtype=complex)
for i in range(5): C=C@G[2*i+1]
sgn=None
for e in (1,-1):
    if all(np.allclose(C@g,e*g.T@C) for g in G): sgn=e
assert sgn is not None
P=[i for i in range(32) if ch[i,i].real>0]; M=[i for i in range(32) if ch[i,i].real<0]
# lam in P; gamma in P ; bilinear gamma C Gamma^m lam
CG=[ (C@g)[np.ix_(P,P)] for g in G]; assert all(np.allclose(c,c.T) for c in CG)
up=[g[np.ix_(M,P)] for g in G]   # P->M
dn=[g[np.ix_(P,M)] for g in G]   # M->P
Cmp=C[np.ix_(P,M)]               # psi_P^T C chi_M
# 4D chirality (first two factors): dotted = sz sz = -1 on indices
g4=kron(sz,sz,I,I,I)
dot=[j for j,i in enumerate(P) if g4[i,i].real<0]; assert len(dot)==8
# index structure: dotted doublet = first two bits {01,10}; SU(4) index = last three bits
def gam(s,t):
    v=np.zeros(16,complex)
    su4=sorted({P[j]%8 for j in dot})
    for j in dot:
        b=P[j]; a=0 if b//8==1 else 1
        v[j]=s[a]*t[su4.index(b%8)]
    return v
rng=np.random.default_rng(1)
rc=lambda n: rng.normal(size=n)+1j*rng.normal(size=n)
g1=gam(rc(2),rc(4))
vec=np.array([g1@c@g1 for c in CG]); assert np.allclose(vec,0); print('rank one: gamma Gamma^m gamma = 0 for all ten m  PASS')
g2=gam(rc(2),rc(4))+gam(rc(2),rc(4)); v2=np.array([g2@c@g2 for c in CG])
assert np.allclose(v2[:4],0) and not np.allclose(v2[4:],0); print('rank two: only transverse 6 nonzero  PASS')
sv,tv=rc(2),rc(4); U,V=gam(sv,tv),gam(rc(2),tv)
assert all(abs(U@c_@V)<1e-12 for c_ in CG); print('[U(s t),V(Fs t)] translation/one-form class = 0  PASS')
iC=0;iA=slice(1,11);iB=11;iAs=slice(12,22);iBs=22;iCs=23;iL=slice(24,40);iLs=slice(40,56);N=56
deg=np.array([0]+[1]*11+[2]*11+[3]+[1]*16+[2]*16)
def ops(p4,gm):
    p=np.zeros(10);p[:4]=p4;p2=p@p
    Q=np.zeros((N,N),complex);h=Q.copy();m=Q.copy()
    Q[iA,iC]=p;Q[iB,iC]=p2
    Q[iAs,iA]=p2*np.eye(10);Q[iBs,iA]=p
    Q[iAs,iB]=-p;Q[iBs,iB]=-1
    Q[iCs,iAs]=-p;Q[iCs,iBs]=p2
    pu=sum(p[a]*up[a] for a in range(10)); pd=sum(p[a]*dn[a] for a in range(10))
    Q[iLs,iL]=pu
    h[iC,iB]=1/p2;h[iA,iAs]=np.eye(10)/p2;h[iBs,iCs]=1/p2;h[iL,iLs]=pd/p2
    for a in range(10):
        m[iL,1+a]=(pd@up[a]-p[a]*np.eye(16))@gm           # lam = F-slash gamma
        m[1+a,iL]=gm@CG[a]                                  # A = gamma Gamma lam
        m[iLs,12+a]=up[a]@gm
        m[12+a,iLs]=gm@(C[np.ix_(P,M)]@(up[a]@pd) ) - p[a]*(gm@Cmp)
    m[iB,iL]=gm@Cmp@pu
    m[iLs,iBs]=-pu@gm
    return Q,h,m
p=rng.normal(size=4)
Q,h,m=ops(p,g1)
assert np.allclose(Q@Q,0) and np.allclose(h@h,0) and np.allclose(Q@h+h@Q,np.eye(N)); print('Q^2=h^2=0, {Q,h}=1 at p!=0  PASS')
e=np.abs(Q@m-m@Q).max(); print('[Q,m] max',e); assert e<1e-10
# m^2 on bosons vanishes; on gaugino exact
mm=m@m; print('m^2 on A:',np.abs(mm[:,iA]).max(),' on lam:',np.abs(mm[:,iL]).max())
def chain(p,n,gm):
    Q,h,m=ops(p,gm); r=h.copy()
    for _ in range(n): r=h@m@r
    return r
worst={}
for n in range(0,6):
    mats=[np.abs(chain(p*s,n,g1)) for s in (1,1e-2)]
    nz=mats[0]>1e-9
    if not nz.any(): print('order gamma^%d chain vanishes identically'%n); worst[n]=None; continue
    k=np.log(mats[1][nz]/mats[0][nz])/np.log(1e-2)
    nm={}
    idx=np.argwhere(nz)
    def name(i):
        for s_,nm_ in ((slice(0,1),'C'),(iA,'A'),(slice(11,12),'B'),(iAs,'A*'),(slice(22,23),'B*'),(slice(23,24),'C*'),(iL,'lam'),(iLs,'lam*')):
            if s_.start<=i<s_.stop: return nm_
    for (i,j),kk in zip(idx,k): nm[(name(j),name(i))]=round(float(kk),3)
    worst[n]=min(k); print('gamma^%d: power of |p| per channel (from,to):'%n,nm,' IR degree 4+k min = %.2f'%(4+min(k)))
    assert 4+min(k)>0
assert worst[5] is None
# general (not rank one) ghost as control
k=[np.abs(chain(p,n,g2)).max() for n in range(6)]; print('rank-two control chain sizes',k)
# The p=0 class: constant flux gives constant gaugino source, b0/L0 misses it
Fm=np.zeros((10,10)); 
def Fsl(F): return sum(F[a,b]*dn[a]@up[b] for a in range(10) for b in range(10))/2
etas=[np.array(x) for x in ([[0,1,0,0],[-1,0,0,0],[0,0,0,1],[0,0,-1,0]],[[0,1,0,0],[-1,0,0,0],[0,0,0,-1],[0,0,1,0]])]
res=[]
for e_ in etas:
    F=np.zeros((10,10));F[:4,:4]=e_; res.append(np.abs(Fsl(F)@g1).max())
print('|F-slash gamma| for the two dualities:',res); assert max(res)>1e-3 and min(res)<1e-12
lam=np.zeros(N,complex); F=np.zeros((10,10));F[:4,:4]=etas[int(np.argmax(res))]; lam[iL]=Fsl(F)@g1
Q,h,m=ops(p*1e-9,g1)
d=(Q@h+h@Q)@lam-lam
print('limit p->0 of ({Q,h}-1) on F.gamma (p!=0):',np.abs(d).max(),'; h alone on it:',np.abs(h@lam).max(),
      '; so with h=0, Q=0 at p=0 the missing term is the whole state, size',np.abs(lam).max())
assert np.abs(h@lam).max()==0
