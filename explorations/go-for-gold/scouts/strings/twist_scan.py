"""Spacing ('coarseness') of extremal Kaluza-Klein charges for type II string on T^d (d=4,5) x twisted circle.
Twist g=(gL,gR) in O(L)xO(L), same action on L*/L => automorphism of the Narain lattice built on L.
Massless parent states carry phases (left set)+(right set), left set={0,+-a1,+-a2,+-a1+-a2}, a1,a2=(th1+-th2)/2.
k = least k such that every multiple of k mod N is carried by a massless state."""
import itertools, numpy as np, sys
from fractions import Fraction as F
from math import lcm
from collections import defaultdict
def cart(t,n):
    M=2*np.eye(n,dtype=int)
    e=[(i,i+1) for i in range(n-1)]
    if t=='D': e=[(i,i+1) for i in range(n-2)]+[(n-3,n-1)]
    for i,j in e: M[i,j]=M[j,i]=-1
    return M
def ds(*Ms):
    n=sum(len(m) for m in Ms);R=np.zeros((n,n),dtype=int);k=0
    for m in Ms: R[k:k+len(m),k:k+len(m)]=m;k+=len(m)
    return R
def short(G,b):
    n=len(G);Gi=np.linalg.inv(G);r=[int(np.sqrt(b*Gi[i,i])+1e-9) for i in range(n)]
    X=np.array(list(itertools.product(*[range(-q,q+1) for q in r])))
    nn=np.einsum('ai,ij,aj->a',X,G,X);return X[(nn<=b)],nn[nn<=b]
def autos(G):
    n=len(G);X,nn=short(G,max(np.diag(G)));XG=X@G
    out=[]
    def rec(im):
        k=len(im)
        if k==n: out.append(np.array([X[i] for i in im]).T);return
        ok=nn==G[k,k]
        for j,i in enumerate(im): ok&=(XG[i]@X.T==G[j,k])
        for c in np.nonzero(ok)[0]: rec(im+[c])
    rec([]);return out
def order(M,mx=200):
    P=M.copy();I=np.eye(len(M),dtype=int);k=1
    while not (P==I).all(): P=P@M;k+=1
    return k
def angles(M):
    N=order(M);w=np.linalg.eigvals(M.astype(float));c=sorted(round(float(np.angle(z))/(2*np.pi)*N)%N for z in w)
    c=[F(int(x),N) for x in c]
    if round(np.linalg.det(M))!=1: return None
    # pair up
    res=[];z=c.count(F(0));h=c.count(F(1,2))
    res+= [F(0)]*(z//2)+[F(1,2)]*(h//2)
    res+=[x for x in c if 0<x<F(1,2)]
    if h%2: return None
    res.sort(); 
    while len(res)>2 and res[0]==0: res=res[1:]
    return tuple(res)
def pset(a1,a2):
    return {(s*a1+t*a2)%1 for s in(-1,0,1) for t in(-1,0,1)}
def analyse(aL,aR):
    a=((aL[0]+aL[1])/2,(aL[0]-aL[1])/2);b=((aR[0]+aR[1])/2,(aR[0]-aR[1])/2);h=F(1,2)
    for s,t in itertools.product((0,h),(0,h)):
        c=[(a[0]+s)%1,(a[1]+s)%1,(b[0]+t)%1,(b[1]+t)%1]
        susy=8*sum(x==0 for x in c)
        # order on whole string spectrum: vector angles and all spinor phases
        N=1
        for x in c: N=lcm(N,x.denominator)   # supercharges; 
        for x in list(aL)+list(aR): N=lcm(N,x.denominator)
        S={(x+y)%1 for x in pset(*c[:2]) for y in pset(*c[2:])}
        S={int(x*N) for x in S}
        k=next(k for k in range(1,N+1) if N%k==0 and all(m in S for m in range(0,N,k)))
        yield c,susy,N,k,sorted(set(range(N))-S)
def main():
    A=lambda n:cart('A',n);A1=np.array([[2]]);Dn=lambda n:cart('D',n)
    A2=A(2)
    L={'D4':Dn(4),'A4':A(4),'A2A2':ds(A2,A2),'A3A1':ds(A(3),A1),'A2A1A1':ds(A2,A1,A1),'A1^4':ds(A1,A1,A1,A1),
       'A2+A2(2)':ds(A2,2*A2),'A2+A1(2)^2':ds(A2,2*A1,2*A1),'A2(2)+A1^2':ds(2*A2,A1,A1),'A2+A2(3)':ds(A2,3*A2),'A4*(5)':np.rint(5*np.linalg.inv(A(4))).astype(int)}
    if len(sys.argv)>1:
        L.update({'A5':A(5),'D5':Dn(5),'D4A1':ds(Dn(4),A1),'A4A1':ds(A(4),A1),'A3A2':ds(A(3),A2),'A2A2A1':ds(A2,A2,A1),'A3A1A1':ds(A(3),A1,A1),'A2A1^3':ds(A2,A1,A1,A1)})
    best=defaultdict(dict)
    for nme,G in L.items():
        Gi=np.linalg.inv(G);d=round(np.linalg.det(G));Ad=np.rint(d*Gi).astype(int)
        au=autos(G);cl=defaultdict(set)
        # action on L*/L: dual basis cols Gi; g*Gi in basis of dual = G g Gi mod G-columns => key = canonical reps
        # reduce v in L* (coords x=Gi*y) mod L: x mod 1
        for M in au:
            an=angles(M)
            if an is None or len(an)>2: continue
            key=((M@Ad)%d).tobytes();cl[key].add(an)
        for k_,s in cl.items():
            for x in s:
                for y in s:
                    for c,su,N,k,miss in analyse(x,y):
                        if (N,k) not in best[su]: best[su][(N,k)]=(nme,[str(z) for z in x],[str(z) for z in y],[str(z) for z in c],miss)
        print(nme,len(au),flush=True)
    for su in sorted(best,reverse=True):
        print('=== supercharges kept',su)
        for (N,k),v in sorted(best[su].items(),key=lambda t:(-t[0][1],-t[0][0])):
            if k>1: print(' N',N,'k',k,v if len(v[4])<30 else v[:4])
main()
