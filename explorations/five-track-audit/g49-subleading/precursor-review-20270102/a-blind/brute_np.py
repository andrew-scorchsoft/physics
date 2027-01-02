"""Raw coloured-partition sum (generic eps, Richardson in d) + direct quadrature, N=3,4, U(N)/SU(N)"""
import numpy as np, sys, itertools, time
from nek import tuples, conj
def raw(a,k,d,nmax):
    N=len(a);e1=1+d;e2=1-d;tot=[0]*(nmax+1)
    for Y in tuples(k,N):
        YT=[conj(t) for t in Y]; num=1;S=0
        for u in range(N):
            for al,row in enumerate(Y[u]):
                for be in range(row):
                    for v in range(N):
                        leg=row-be-1; arm=(YT[v][be] if be<len(YT[v]) else 0)-al-1
                        A=-1j*(a[u]-a[v])-e1*arm+e2*(leg+1)-1
                        num=num*A*A/(A*A-1);S=S+1/(A*A)
        z=2*num*S
        p=[0]+[sum(x**J for x in a)+0j for J in range(1,nmax+1)]
        for u in range(N):
            for al,row in enumerate(Y[u]):
                for be in range(row):
                    c=a[u]+1j*(al*e1+be*e2)
                    for J in range(1,nmax+1): p[J]=p[J]-(c**J+(c+2j)**J-(c+1j*e1)**J-(c+1j*e2)**J)
        e=[1+0j]
        for m in range(1,nmax+1): e.append(sum((-1)**(i-1)*e[m-i]*p[i] for i in range(1,m+1))/m)
        for n in range(nmax+1): tot[n]=tot[n]+z*e[n]
    return tot
def run(N,k,y,su,n,W):
    s2=1/(4*np.pi*y); s=np.sqrt(s2)
    # orthonormal coords: traceless part R^{N-1}, each variance s2; trace coordinate by 3..5-pt Gauss-Hermite
    B=np.zeros((N,N-1))
    for j in range(1,N): B[:j,j-1]=1/np.sqrt(j*(j+1)); B[j,j-1]=-j/np.sqrt(j*(j+1))
    off=[0.137,0.211,0.071][:N-1]
    g1=[(np.arange(n)-n/2+o)*(2*W/n) for o in off]
    G=np.meshgrid(*g1,indexing='ij'); X=np.stack([q.ravel() for q in G])*s
    wt=np.exp(-np.sum(X**2,0)/(2*s2)); ah=B@X
    for i in range(N):
        for j in range(i): wt=wt*(ah[i]-ah[j])**2
    keep=wt>1e-17*wt.max(); wt=wt[keep];ah=ah[:,keep]
    if su: tl=[(0.,1.)]
    else:
        xs,ws=np.polynomial.hermite_e.hermegauss(N+1); tl=[(t*s/np.sqrt(N),w/np.sqrt(2*np.pi)) for t,w in zip(xs,ws)]
    num=den=dis=0
    sD=s2*(1+1/N if su else 1)
    co=[sD**(j/2)*float(np.prod(np.arange(j-1,0,-2))) if j%2==0 else 0 for j in range(N+1)]
    for t,w in tl:
        a=[ah[i]+t for i in range(N)]
        R=0
        for c,d in ((-1/3,2e-3),(4/3,1e-3)):
            r=raw(a,k,d,N); R=[c*q+(R[i] if isinstance(R,list) else 0) for i,q in enumerate(r)]
        e=[np.ones_like(a[0])]+[0]*N
        for x in a: e=[e[0]]+[e[i]+x*e[i-1] for i in range(1,N+1)]
        DD=sum(co[j]*e[N-j] for j in range(N+1)); DY=sum(co[j]*R[N-j] for j in range(N+1))
        num+=w*np.sum(wt*DY*DD);den+=w*np.sum(wt*DD*DD);dis+=w*np.sum(wt*R[0])
    return num/den-dis/np.sum(wt)
if __name__=="__main__":
    import kernel
    from flint import arb,ctx
    ctx.prec=300
    for N,k,y,n in ((3,1,1.,90),(3,2,1.,90),(3,3,1.,90),(3,4,0.5,90),(4,1,0.5,46),(4,2,0.5,46),(4,3,0.5,46)):
        for su in ((True,False) if N==3 else (True,)):
            t=time.time(); v=run(N,k,y,su,n,9)
            print(N,k,y,'SU' if su else 'U','raw+quadrature %.10f %+.1ei'%(v.real,v.imag),'kernel',kernel.C(k,N,arb(y),su).real.str(12,radius=False),round(time.time()-t,1),flush=True)
