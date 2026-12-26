from weights import *
print("== claim 6: SL(32,C), V=(2,1)x16, matter 28 V + L2 V*")
V=lor(1,0,fam16); n=dim(V)
U=add(scale(V,28),L2(dual(V)))
ad=mul(V,dual(V)); print("n",n,"cubic trace",28-(n-4),"families",families(U),
 "gauge spins all whole:",all((k[0]+k[1])%2==0 for k in ad))
# cross-check cubic traces directly: Tr_R(X^3) for a generic traceless diagonal X
import random
from fractions import Fraction as Q
def cub(n,kind,rng=random.Random(1)):
    x=[rng.randint(-9,9) for _ in range(n-1)]; x.append(-sum(x)); t=sum(a**3 for a in x)
    s={'L':sum((x[i]+x[j])**3 for i in range(n) for j in range(i)),
       'S':sum((x[i]+x[j])**3 for i in range(n) for j in range(i+1)),
       'H':sum((x[i])**3 for i in range(n))*n}[kind]  # VxVbar: the other factor just multiplies by n
    return Q(s,t)
print("direct L2 index",cub(32,'L'),"S2",cub(32,'S'))
print("== same for a real group: SL(64,R), V_C=(2,1)16+(1,2)16bar, matter 60 V+L2 V*")
Vr=lor(1,0,fam16); Vr=add(Vr,bar(Vr)); n=dim(Vr)
def fam_real(W):
    assert W==bar(W); d=add(W,scale(dual(W),-1))
    if not d: return 0
    k=next(iter(F)); m=d[k]/F[k]; return m if d==scale(F,int(m)) else None
print("n",n,"cubic",60-(n-4),"families",fam_real(add(scale(Vr,60),L2(dual(Vr)))))
print("== claims 4 and 7 without anomaly freedom: V alone")
print(" SL(64,R), one V:",fam_real(Vr)," SL(96,C), V=(2,1)x3x16, one V:",families(scale(lor(1,0,fam16),3)))
print("== claim 5, my own Pati-Salam guess V=(2,1)2_L+(1,2)2_R+4")
PS4=add(K(3,1,1),K(1,1,-3)); L=K(1,2,0); R=add(K(1,1,3),K(1,1,-3))
def VC(k): return add(lor(1,0,L),lor(0,1,R),scale(PS4,k))
V=VC(1); n=dim(V); H=mul(dual(V),bar(dual(V)))
U=add(L2(dual(V)),scale(S2(V),2),H)
print(" n",n,"cubic, VxVbar as a complex matrix:",-(n-4)+2*(n+4)-2*n,"; as one Hermitian matrix:",-(n-4)+2*(n+4)-n,"direct",cub(n,'L'),cub(n,'S'),cub(n,'H'))
print(" families",families(U))
# Hermitian version: W_C contains H once
W=add(L2(dual(V)),scale(S2(V),2)); W=add(W,bar(W),H); print(" families with one Hermitian copy",fam_real(W))
V=VC(3); n=dim(V); U=add(scale(L2(V),3),scale(S2(dual(V)),2)); print(" n",n,"cubic",3*(n-4)-2*(n+4),"families",families(U))
