"""Checks for BLIND.md.  Full state vectors, every layer, plus large-n binomial sums."""
import numpy as np
from math import comb, pi, sqrt, ceil, log2
from scipy.stats import unitary_group
from scipy.special import gammaln
I=np.eye(2); X=np.array([[0,1],[1,0]]); Z=np.diag([1,-1]); H=np.array([[1,1],[1,-1]])/sqrt(2)
CX=np.array([[1,0,0,0],[0,1,0,0],[0,0,0,1],[0,0,1,0]]); CZ=np.diag([1,1,1,-1])
def rx(t): return np.cos(t)*I+1j*np.sin(t)*X
def ry(b): return np.array([[np.cos(b),-np.sin(b)],[np.sin(b),np.cos(b)]])
def app(V,g,qs):                     # V: array (2,)*q + (cols,)
    k=len(qs); g=np.reshape(g,(2,)*(2*k))
    return np.moveaxis(np.tensordot(g,V,axes=(list(range(k,2*k)),qs)),list(range(k)),qs)
def start(n,a):                      # qubits 0..n-1 = R, then a ancillas; columns = x
    V=np.zeros((2**n,2**a,2**n),complex); V[np.arange(2**n),0,np.arange(2**n)]=1
    return V.reshape((2,)*(n+a)+(2**n,))
def split(V,n):                      # error e(x) and the matrix B
    M=V.reshape(2**n,-1,2**n).copy(); d=np.arange(2**n)
    M[d,:,d]=0
    return (abs(M)**2).sum((0,1)), M.reshape(-1,2**n)
def bestG(V,n):                      # optimal verdict, R read in the computational basis
    M=V.reshape(2**n,-1,2**n); u=M.sum(2)/2**(n/2); G=0
    for y in range(2**n):
        A=np.outer(u[y],u[y].conj())-M[y]@M[y].conj().T/2**n
        G+=np.abs(np.linalg.eigvalsh(A)).sum()/2
    return G
def run(n,a,layers):
    V=start(n,a); es=[]
    for L in layers:
        for g,q in L: V=app(V,g,q)
        es.append(split(V,n)[0].max())
    return V,es
def fan(q):                          # log-depth fan-out from q[0]
    out=[];m=1
    while m<len(q):
        out.append([(CX,[q[i],q[i+m]]) for i in range(min(m,len(q)-m))]); m*=2
    return out
def ctrl(U): return np.block([[np.eye(2),np.zeros((2,2))],[np.zeros((2,2)),U]])
if __name__=="__main__":
    rng=np.random.default_rng(1)
    print("1. random near-identity circuits: ||B_T|| <= bound")
    worst=0
    for trial in range(200):
        n,a=3,3; V=start(n,a); s=0; prev=0; eps=10**rng.uniform(-3,0)
        for t in range(rng.integers(1,8)):
            p=rng.permutation(n+a)
            for i in range(0,n+a,2):
                w,v=np.linalg.eigh(unitary_group.rvs(4,random_state=rng)+0j) if False else np.linalg.eigh((lambda m:m+m.conj().T)(rng.normal(size=(4,4))+1j*rng.normal(size=(4,4))))
                V=app(V,(v*np.exp(1j*eps*w))@v.conj().T,[p[i],p[i+1]])
            e,B=split(V,n); e=e.max(); s+=sqrt(prev)+sqrt(1.5*n)*(sqrt(e)+sqrt(prev)); prev=e
            worst=max(worst,np.linalg.norm(B,2)/s)
        b=np.linalg.norm(B,2); assert bestG(V,n)<=b+b*b/2+e/2+1e-9
    print("   largest ratio ||B||/bound =",round(worst,3))
    print("2. Circuit B (pairs), full state vector")
    for n in (4,):
        g=list(range(n,2*n)); h=n//2
        for t in (1,2):
            th=pi/(2*t*n); U=np.cos(th)*np.eye(4)+1j*np.sin(th)*np.kron(X,X)
            lay=[[(H,[g[0]])]]+fan(g)+[[(CZ,[g[i],i]) for i in range(h)]]
            lay+=[[(U,[i,h+(i+s)%h]) for i in range(h)] for s in range(t)]+[[(CZ,[g[i],i]) for i in range(h)]]
            V,es=run(n,n,lay); print("   n,t",n,t,"G",round(bestG(V,n),4),"max e",round(max(es),4),"bound",round(pi**2/8/n/t,4))
    print("3. Circuit C (k=2), full state vector, n=4")
    n=4; g=list(range(n,2*n)); cU=[[(ctrl(rx(pi/n)),[g[i],i]) for i in range(n)]]
    for N in (1,2,4,8):
        d=pi/2/N; lay=[]
        for b in range(N):
            for j,c in enumerate((1,-2,1)):
                lay.append([(ry(c*d/4),[g[0]])])
                if j<2: lay+=fan(g)+cU+fan(g)[::-1]
        V,es=run(n,n,lay); print("   N",N,"G",round(bestG(V,n),4),"max e",round(max(es),5),"e(end)",round(es[-1],5))
    print("4. Circuit C, binomial sums, all stages: e*n*N^2, against the proved bound")
    for n in (64,1024,16384):
        w=np.exp(gammaln(n+1)-gammaln(np.arange(n+1)+1)-gammaln(n-np.arange(n+1)+1)-n*np.log(2)); w/=w.sum()
        ph=np.exp(1j*pi*(n-2*np.arange(n+1))/n)
        for k,N in ((2,2),(2,8),(2,32),(4,32),(4,128)):
            d=pi/2/N; f=np.zeros((2,n+1),complex); f[0]=1; em=0
            for b in range(N):
                for j in range(k+1):
                    f=ry((-1)**j*comb(k,j)*d/2**k)@f
                    if j<k:
                        f[1]=f[1]*ph
                        em=max(em,1-(abs(f@w)**2).sum())
            df=np.prod(np.arange(1,2*k,2.0))
            bd=pi**2/(2*N*sqrt(n))*(pi*sqrt(k)/4+.5)+pi/2*sqrt(df)*(pi**2/4/n)**(k/2)
            G=abs(f[1,0])**2-(abs(f[1])**2)@w
            assert em<=bd**2
            print(f"   n={n} k={k} N={N}: G={G:.4f} e={em:.2e} e*n*N^2={em*n*N*N:.2f} proved<={bd**2:.2e}")
    print("5. one layer, input (|+^n>+i|-^n>)/sqrt2: TV distance vs sqrt(n e)")
    for n in (4,10,100):
        th=.1/n; print("  ",n,round(.5*np.sin(2*n*th),5),round(sqrt(n*(1-np.cos(th)**(2*n))),5))
    print("6. gap circuit: blocks of m, exp(iE Z_g sum P_block)")
    from scipy.stats import binom
    for n,m in ((64,2),(64,4),(64,8),(1024,16)):
        N=n//m; E=pi*m/4/n; q=np.arange(N+1); p=binom.pmf(q,N,2.0**-m)
        G=.5-.5*(p@np.sin(2*E*q)); e=2*abs(p@((np.sin(E*(q-N*2.0**-m)/2))**2)*1)*2-0  # upper estimate
        e=E**2*N*2.0**-m
        print(f"   n={n} m={m}: G={G:.4f} e<={e:.2e}, formula {pi**2/16*m/n*2.0**-m:.2e}")
