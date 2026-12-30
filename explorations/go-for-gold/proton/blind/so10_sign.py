# explicit SO(10) 16: relative sign/size of X and X' contributions to (uc+ dc+)(u e), (uc+ dc+)(d nu), (uc+ ec+)(u d)
import numpy as np, itertools
s1=np.array([[0,1],[1,0]],complex);s2=np.array([[0,-1j],[1j,0]]);s3=np.diag([1,-1]).astype(complex);I=np.eye(2)
def kron(L):
    r=np.eye(1)
    for m in L:r=np.kron(r,m)
    return r
G=[]
for k in range(5):
    for s in (s1,s2): G.append(kron([s3]*k+[s]+[I]*(4-k)))
chi=np.eye(32,dtype=complex)
for g in G: chi=chi@g
chi=(-1j)**5*chi; ev=np.real(np.diag(chi)); idx=[i for i in range(32) if ev[i]>0]
S=lambda a,b:(-0.5j*G[a]@G[b])[np.ix_(idx,idx)]
H=[np.real(np.diag(S(2*k,2*k+1))) for k in range(5)]
w=np.round(np.array(H).T,3) # weights +-1/2; colour k=0,1,2 ; weak k=3,4
# T3L=(w4-w5)/2 , T3R=(w4+w5)/2, B-L = -/+2/3 sum
T3L=(w[:,3]-w[:,4])/2;T3R=(w[:,3]+w[:,4])/2;BL=2/3*(w[:,0]+w[:,1]+w[:,2])
if sorted(set(np.round(BL[np.abs(T3L)>.1],2)))!=[-1.0,0.33]: BL=-BL
print('doublet B-L',set(np.round(BL[np.abs(T3L)>.1],2)))
Y=T3R+BL/2;Q=T3L+Y
print(sorted(zip(np.round(Q,2),np.round(Y,2),np.round(T3L,1))))
def find(q,y): return [i for i in range(16) if abs(Q[i]-q)<.01 and abs(Y[i]-y)<.01]
u,d,nu,e,uc,dc,ec,nc=[find(*x) for x in((2/3,1/6),(-1/3,1/6),(0,-.5),(-1,-.5),(-2/3,-2/3),(1/3,1/3),(1,1),(0,0))]
Yop=np.diag(Y)
gens=[S(a,b) for a in range(6) for b in range(6,10)]
# project on |ad Y|=5/6 or 1/6
def tens(target):
    M=np.array(gens); n=len(M); ad=np.zeros((n,n),complex)
    for i in range(n):
        c=Yop@M[i]-M[i]@Yop
        for j in range(n): ad[j,i]=np.trace(M[j]@c)/np.trace(M[j]@M[j])
    v,W=np.linalg.eigh(ad); K=[k for k in range(n) if abs(abs(v[k])-target)<1e-6]
    P=sum(np.outer(W[:,k],W[:,k].conj()) for k in K)   # real symmetric projector
    assert np.abs(P.imag).max()<1e-12
    return np.einsum('ab,aij,bkl->ijkl',P.real,M,M),len(K)
TX,nx=tens(5/6);TP,np_=tens(1/6);print('dims',nx,np_)
# colour weights: anticolour i of uc, k of dc, colour j of q: need colour singlet
def show(name,A,B,C,D):
    # (A+^f B+^g)(C^f D^g) from T[A,C]T[B,D]  and  (A+^f B+^g)(C^g D^f) from T[A,D]T[B,C]
    for i in A:
     for k in B:
      for j in C:
       for l in D:
        r=[T[i,j,k,l]+T[k,l,i,j] for T in(TX,TP)];q=[T[i,l,k,j]+T[k,j,i,l] for T in(TX,TP)]
        if max(map(abs,r+q))>1e-9: print(name,'direct[A-C,B-D] X,Xp',np.round(r,3),' crossed[A-D,B-C] X,Xp',np.round(q,3)); return
show('uc dc | u e ',uc,dc,u,e); show('uc dc | d nu',uc,dc,d,nu); show('uc ec | u d ',uc,ec,u,d); show('dc nc|u d',dc,nc,u,d)
# all colour assignments: ratio crossed(Xp)/direct(X)
R=[]
for i in uc:
  for k in dc:
    for (C,D) in((u,e),(d,nu)):
      for j in C:
        for l in D:
          a=TX[i,j,k,l]*2;b=TP[i,l,k,j]*2
          if abs(a)>1e-9 or abs(b)>1e-9:R.append(b/a)
print('ratio Xprime/X for every colour:',set(np.round(R,6)))
