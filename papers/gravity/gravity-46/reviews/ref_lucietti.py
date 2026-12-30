"""The matrix on the nine three-centre 5D black holes of Katona and Lucietti (2206.11782, Table in App. D), minimal supergravity, plus their
random scan: horizon at the origin, two smooth centres. They want K^2+HL>0 and g^tt<0; the matrix should decide both."""
import numpy as np
from ref_common import *
def build(hh,k1,k2,X):
    q=np.array(hh,float); k=np.array([0,k1,k2]); l=np.array([0,-k1**2/q[1],-k2**2/q[2]]); m=np.array([0,k1**3/(2*q[1]**2),k2**3/(2*q[2]**2)])
    ch=lambda V,K,L,M: np.array([[V,-K],[-K,-L],[-K,-L],[-L,-2*M]])
    G=[ch(q[a],k[a],l[a],m[a]) for a in range(3)]; L0=ch(0,0,1,0); M0=ch(0,0,0,1); C=ch(0,0,1,0)
    D=np.linalg.norm(X[:,None]-X[None],axis=2)+np.eye(3); A=np.zeros((3,3)); r=np.zeros(3)      # unknowns l0, m0, constant in M
    for a in range(3):
        r[a]=-(sy(G[a],C)+sum(sy(G[a],G[b])/D[a,b] for b in range(3) if b!=a)); A[a,2]=sy(G[a],M0)
        for j,U in enumerate((L0,M0)):
            A[a,j]=(sum(sy(U,G[b])/D[0,b] for b in (1,2))+0 if a==0 else sy(G[a],U)/D[a,0])
        if a==0: A[0,0]+=sy(L0,C); A[0,1]+=sy(M0,C); r[0]-=0
    s=np.linalg.lstsq(A,r,rcond=None)[0]; G[0]=G[0]+s[0]*L0+s[1]*M0; return G,C+s[2]*M0,s
rng=np.random.default_rng(2)
tab=[(1,1,-1,-3.467,-7.256,.2422,-5.083,1.606),(1,1,-1,1.112,-5.219,1.479,.3712,1.81),(1,1,-1,-1.009,9.371,8.756,9.13,-9.022),(-1,1,1,-8.155,-9.288,1.562,7.167,-5.651),
(-1,1,1,-3.061,-5.43,.02954,-2.2,7.453),(-1,1,1,6.501,7.217,2.931,.6217,-6.93),(3,-1,-1,5.049,7.799,.2238,-8.775,3.644),(3,-1,-1,-9.477,-8.117,7.736,-.3053,.4992),(3,-1,-1,7.571,5.287,9.393,.315,-1.048)]
for t in tab:
    X=np.array([[0,0,0],[0,0,t[5]],[t[7],0,t[6]]]); G,h,s=build(t[:3],t[3],t[4],X); M,err=Mat(G,h,X); print(t[:3],"l0 %.2f"%s[0],"Denef %.0e"%err,"horizon ok",np.linalg.det(T(G[0],G[0]))>0,"least eigenvalue %.2e"%least(G,M),"causal where sampled",causal(G,h,X,probe(X,rng,20000))[0])
c={}
for _ in range(60000):
    hh=[(1,1,-1),(-1,1,1),(3,-1,-1)][rng.integers(3)]; k1,k2=rng.normal(size=2)*5; X=np.array([[0,0,0],[0,0,rng.normal()*5],[rng.normal()*5*(rng.random()<.7),0,rng.normal()*5]])
    G,h,s=build(hh,k1,k2,X); M,err=Mat(G,h,X)
    if err>1e-9 or np.linalg.eigvalsh(T(G[0],G[0]))[0]<=0: continue
    mass=s[0]-hh[1]*k1**2-hh[2]*k2**2+(k1+k2)**2; e=least(G,M)
    if abs(e)<1e-9: continue
    ok=causal(G,h,X,probe(X,rng,1500))[0]
    if e<=0 and ok: ok=causal(G,h,X,probe(X,rng,100000,-7,5))[0]
    k=(bool(e>0),ok,bool(mass>0)); c[k]=c.get(k,0)+1
print("(M>0, causal where sampled, mass>0): count",c)
