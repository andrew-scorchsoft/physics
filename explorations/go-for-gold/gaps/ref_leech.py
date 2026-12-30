"""Referee's own Leech lattice and Co0 elements; finds one element for every frame shape with >=4 fixed directions, plus the k=24 shape.
Tests: does the string lift double the order of g (x.g^{N/2}x odd), on all charges and on neutral ones? How many extra T^5 (affine) versions exist?
usage: ref_leech.py reps.npz"""
import numpy as np, itertools, sys
from math import gcd, lcm, prod
from fractions import Fraction as F
from flint import fmpz_mat, fmpq_mat, fmpz
QR={i*i%23 for i in range(1,23)};INF=23
wd=[sum(1<<((q+s)%23) for q in QR|{0}) for s in range(23)]
wd=[w|((bin(w).count('1')%2)<<23) for w in wd]
B=[]
for w in wd+[(1<<24)-1]:
    for b in B: w=min(w,w^b)
    if w: B.append(w)
code=[0]
for b in B: code+=[c^b for c in code]
assert len(code)==4096 and sorted({bin(c).count('1') for c in code})==[0,8,12,16,24]
V=lambda c:np.array([c>>i&1 for i in range(24)])
cs=set(code)
inv=lambda x:pow(x,21,23)
def perm(f): return [f(x) for x in range(24)]
P=[perm(lambda x:INF if x==INF else (x+1)%23),perm(lambda x:INF if x==INF else x*2%23),perm(lambda x:0 if x==INF else INF if x==0 else -inv(x)%23),
   perm(lambda x:INF if x==INF else 0 if x==0 else (x**3*inv(9)%23 if x in QR else 9*x**3%23))]
def pm(p):
    M=np.zeros((24,24),int)
    for i,j in enumerate(p): M[i,j]=1
    return M
for p in P: assert all(sum(1<<p[i] for i in range(24) if c>>i&1) in cs for c in B)
octs=[c for c in code if bin(c).count('1')==8]
T=15;sext=[T]+[o^T for o in octs if o&T==T];assert len(sext)==6 and sum(sext)==(1<<24)-1
xi=np.zeros((24,24))
for k,t in enumerate(sext):
    v=V(t);xi+=(np.outer(v,v)/2-np.diag(v))*(-1 if k==0 else 1)
gens=[pm(p).astype(float) for p in P]+[np.diag(1.-2*V(octs[0])),xi]
L=[2*V(o) for o in octs]+[np.array([-3]+[1]*23)]+[4*(np.eye(24,dtype=int)[0]+s*np.eye(24,dtype=int)[i]) for i in range(1,24) for s in (1,-1)]
H=np.array(fmpz_mat([[int(x) for x in r] for r in L]).hnf().tolist()[:24]).astype(int);H=np.array(fmpz_mat(H.tolist()).lll().tolist()).astype(int)
G=H@H.T//8;Hi=np.linalg.inv(H)
assert fmpz_mat(G.tolist()).det()==1 and all(G[i,i]%2==0 for i in range(24)) and (H@H.T%8==0).all()
for g in gens: t=H@g@Hi;assert abs(t-np.rint(t)).max()<1e-9
def frame(tr,N):
    m={}
    for a in range(1,N+1):
        if N%a==0: m[a]=(tr[a]-sum(b*c for b,c in m.items() if a%b==0))//a
    return {a:c for a,c in m.items() if c}
nm=lambda m:'.'.join(f'{a}^{c}' for a,c in m.items())
want={l.split()[0] for l in open('ref_shapes.txt')}
got={};rng=np.random.default_rng(7);W=np.eye(24)
while len(got)<len(want):
    for _ in range(3): W=np.round(W@gens[rng.integers(6)]*8)/8
    for s in (1,-1):
        X=s*W;Q=np.eye(24);pw=[Q]
        while True:
            Q=np.round(Q@X*8)/8;pw.append(Q)
            if np.trace(Q)>23.9: break
        N=len(pw)-1;tr=[int(round(np.trace(q))) for q in pw]
        for d in range(1,N+1):
            if N%d==0:
                n=N//d;f=nm(frame([tr[(d*k)%N] for k in range(n+1)],n))
                if f in want and f not in got: got[f]=np.rint(H@pw[d%N]@Hi).astype(int)
fm=lambda A:fmpz_mat([[int(x) for x in r] for r in A])
def ker(A):   # primitive basis of {x: xA=0}
    A=fm(A).transpose();K,r=A.nullspace();K=K.transpose().tolist()[:r]
    if not r: return np.zeros((0,A.ncols()),dtype=object)
    K=fmpz_mat(K);S=saturate(K);return np.array([[int(x) for x in row] for row in S.tolist()],dtype=object)
def saturate(K):
    r=K.nrows();h=K.transpose().hnf();Hr=fmpz_mat(h.tolist()[:r])       # K^T = U Hr^... ; rows of K = Hr^T * unimodular part
    X=(fmpq_mat(Hr.transpose()).inv()*fmpq_mat(K));return X.numer_denom()[0]
if __name__=='__main__':
    II=np.zeros((26,26),int);II[:24,:24]=G;II[24,25]=II[25,24]=-1
    for f in sorted(got,key=lambda s:(len(s),s)):
        A=got[f];m={int(t.split('^')[0]):int(t.split('^')[1]) for t in f.split('.')};N=lcm(*m)
        assert (A@G@A.T==G).all()
        I=ker(A-np.eye(24,dtype=int));dI=abs(int(fm(I@G@I.T).det())) if len(I) else 1
        C=ker(np.array(G@I.T)) if len(I) else np.eye(24,dtype=object)
        P=np.linalg.matrix_power(A,N//2) if N%2==0 else None
        dbl=dn=False
        if N%2==0: q=np.diag(P@G)%2;dbl=bool(q.any());dn=any(int(c@P@G@c)%2 for c in C)
        idx=F(1)
        for a,c in m.items(): idx*=F(a)**c
        E=-F(1,24)*sum(F(c,a) for a,c in m.items());lam=((-E*N)%1).denominator
        extra=''
        if idx/dI>1 and len(I)>=4:          # affine versions (T^5): A followed by translation b in C, b mod (1-A)Lambda
            seen=[0,0,0]
            for t in range(60):
                b=(rng.integers(-3,4,size=len(C))@C).astype(int) if t else np.zeros(24,int)
                M=np.zeros((26,26),int);M[:24,:24]=A;M[:24,25]=A@G@b;M[24,:24]=b;M[24,24]=1;M[24,25]=int(b@G@b)//2;M[25,25]=1
                assert (M@II@M.T==II).all()
                if N%2: continue
                Q=np.linalg.matrix_power(M.astype(object),N//2);assert (Q@Q==np.eye(26,dtype=object)).all()
                d1=bool((np.diag(Q@II)%2).any());I2=ker(M-np.eye(26,dtype=int));C2=ker(II@I2.T);d2=any(int(c@Q@II@c)%2 for c in C2)
                seen[0]+=1;seen[1]+=d1;seen[2]+=d2
            extra=f'affine samples {seen[0]}: doubled {seen[1]}, doubled on neutral {seen[2]}'
        print(f'{f:34} N={N} lam={lam} det I={dI} [C:(1-g)L]={idx/dI} doubles={dbl} on neutral charges={dn} {extra}',flush=True)
    np.savez(sys.argv[1],G=G,**got)
