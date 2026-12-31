# Independent construction, exact arithmetic mod p (p=1 mod 8 so i, sqrt2 exist). Written before reading any audit code.
import numpy as np, itertools, random
from flint import nmod_mat
import os
P=int(os.environ.get("PRIME","2147483249"))
while True:
    from sympy import isprime
    if P%8==1 and isprime(P): break
    P-=1
def sqrtm(a):
    from sympy.ntheory import sqrt_mod
    return int(sqrt_mod(a%P,P))
I=sqrtm(-1); inv=lambda x: pow(int(x)%P,P-2,P)
half=inv(2)
def mm(A,B): # exact modular matmul on object or int64 arrays, small sizes
    return np.array(np.dot(np.asarray(A,dtype=object),np.asarray(B,dtype=object))%P,dtype=object)
O=lambda *s: np.zeros(s,dtype=object)
# --- printed tensors ---
def eps3(a,b,c): return (a-b)*(b-c)*(c-a)//2
eta=O(3,4,4); etab=O(3,4,4)       # (A.6)
for a in range(3):
    for m in range(3):
        for n in range(3): eta[a,m,n]=etab[a,m,n]=eps3(a,m,n)
    eta[a,3,a]=1; eta[a,a,3]=-1; etab[a,3,a]=-1; etab[a,a,3]=1
Sig=O(6,4,4); Sigb=O(6,4,4)       # (A.7)
for a in range(3):
    Sig[a]=eta[a]; Sigb[a]=-eta[a]; Sig[a+3]=I*etab[a]; Sigb[a+3]=I*etab[a]
Sig%=P; Sigb%=P
tau=np.array([[[0,1],[1,0]],[[0,-I],[I,0]],[[1,0],[0,-1]]],dtype=object)
id2=np.eye(2,dtype=int).astype(object)
sg=np.array([I*tau[0],I*tau[1],I*tau[2],id2],dtype=object)%P   # mu=1,2,3,4 ; identity = 4th (A.2)
sgb=np.array([-I*tau[0],-I*tau[1],-I*tau[2],id2],dtype=object)%P
for a in range(6):
    for b in range(6):
        assert ((mm(Sig[a],Sigb[b])+mm(Sig[b],Sigb[a])-2*(a==b)*np.eye(4,dtype=int))%P==0).all()
eu=np.array([[0,1],[-1,0]],dtype=object); ed=-eu   # eps^{12}=+1 ; eps_{dot1dot2}=-1
# sigmabar^{mu nu} = i etaS^c tau^c  -> etaS derived from (A.2),(A.3), compare with (A.6)
sbmn=O(4,4,2,2)
for m in range(4):
    for n in range(4): sbmn[m,n]=(half*(mm(sgb[m],sg[n])-mm(sgb[n],sg[m])))%P
etaS=O(3,4,4)
for c in range(3):
    for m in range(4):
        for n in range(4):
            v=int(np.trace(mm(sbmn[m,n],tau[c]))*half*inv(I))%P
            etaS[c,m,n]= v if v<P//2 else v-P
if __name__=="__main__":
    print("etaS from (A.2) equals (A.6) etabar? ",(etaS==etab).all()," equals eta?",(etaS==eta).all())
    d=[(c+1,m+1,n+1,int(etaS[c,m,n]),int(etab[c,m,n])) for c in range(3) for m in range(4) for n in range(4) if etaS[c,m,n]!=etab[c,m,n]]
    print("mismatching components (c,mu,nu,derived,printed):",d)
