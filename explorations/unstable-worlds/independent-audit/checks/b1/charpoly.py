"""Characteristic polynomial P(lam;m) of m^2L^2 on the 12-dim physical odd sector, exact over Q(m); Sturm certificates."""
import pickle
from flint import fmpq_poly,fmpq,fmpz_poly,fmpq_mat,fmpz,arb,ctx as fctx
names,out=pickle.load(open('gram.pkl','rb'))
fq=lambda s: fmpq(*[int(t) for t in s.split('/')]) if '/' in s else fmpq(int(s))
pol=lambda l: fmpq_poly([fq(s) for s in l])
G={k:(pol(n),pol(d)) for k,(n,d) in out.items()}
ev=lambda k,x:(G[k][0](x)/G[k][1](x))
def mats(x):
    V=fmpq_mat(12,12,[ev(('V',a,b),x) for a in names for b in names]);K=fmpq_mat(12,12,[ev(('K',a,b),x) for a in names for b in names])
    return V,K,ev('S',x)
def P_at(x):
    V,K,S=mats(x); return (K.inv()*V*(24/S)).charpoly()
def interp(xs,ys):
    # Newton interpolation over Q
    n=len(xs);c=list(ys)
    for j in range(1,n):
        for i in range(n-1,j-1,-1): c[i]=(c[i]-c[i-1])/(xs[i]-xs[i-j])
    p=fmpq_poly([0])
    for i in range(n-1,-1,-1): p=p*fmpq_poly([-xs[i],1])+c[i]
    return p
def ratrec(xs,ys):
    """rational function from samples by Cauchy/EEA interpolation (minimal total degree), verified on extra samples"""
    n=len(xs)-6
    N=fmpq_poly([1])
    for x in xs[:n]: N*=fmpq_poly([-x,1])
    f=interp(xs[:n],ys[:n]);r0,r1=N,f;t0,t1=fmpq_poly([0]),fmpq_poly([1]);best=None
    while True:
        d=(max(r1.degree(),0)+t1.degree())
        if best is None or d<best[0]: best=(d,r1,t1)
        if r1.degree()<=0: break
        q=r0//r1;r0,r1=r1,r0-q*r1;t0,t1=t1,t0-q*t1
        l=r1[max(r1.degree(),0)]
        if l!=0: r1=r1/l;t1=t1/l
        else: 
            best=min(best,(t1.degree(),r1,t1),key=lambda z:z[0]);break
    d,p,q=best
    assert all(p(x)==y*q(x) for x,y in zip(xs,ys)),'bad reconstruction'
    assert d+2<n,'too few samples'
    return p,q
if __name__=="__main__":
    xs=[fmpq(i) for i in range(-30,120) if i not in (8,14,2,68)]
    good=[];Ps=[]
    for x in xs:
        try: Ps.append(P_at(x));good.append(x)
        except ZeroDivisionError: print('skip degenerate basis at m=',x)
    xs=good
    co=[]
    for k in range(12):
        p,q=ratrec(xs,[P[k] for P in Ps]);co.append((p,q));print(k,p.degree(),q.degree(),q.factor()[1])
    den=fmpq_poly([1])
    for p,q in co: den=den*q//(den.gcd(q))
    den=den/den[den.degree()]
    cs=[p*(den//q) for p,q in co]+[den]
    pickle.dump([[str(c) for c in p] for p in cs],open('P.pkl','wb'))
    print('den',den.factor())
