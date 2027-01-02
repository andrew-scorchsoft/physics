"""Exact one-dimensional-integral formula for C_{k,N}(y), U(N) and SU(N).  Uses python-flint."""
from flint import arb, acb, acb_mat, ctx, fmpq
import math
I=acb(0,1)
def seqs(z,n):
    phi=[acb(1)]; 
    w=(-(z*z)/2).exp()*((-I*z/arb(2).sqrt()).erfc())
    psi=[-I*(arb.pi()/2).sqrt()*w]
    for i in range(n):
        s1=arb(i+1).sqrt(); s0=arb(i).sqrt()
        phi.append((z*phi[i]-(s0*phi[i-1] if i else 0))/s1)
        psi.append((z*psi[i]-(s0*psi[i-1] if i else 0)-(1 if i==0 else 0))/s1)
    return phi,psi
def integrand(x,P,Q,N,c):
    """returns (numerator integrand, disconnected integrand)"""
    S=P+Q; z0=x+I*S
    phi,psi=seqs(z0,N+1)
    sq=[arb(i).sqrt() for i in range(N+2)]
    def X(i,j):
        if i==j: return x
        if abs(i-j)==1: return acb(-sq[max(i,j)])
        return acb(0)
    K=I*P*Q*S
    rows=[]
    for i in range(N):
        r=[]
        for j in range(N):
            v=K*phi[min(i,j)]*psi[max(i,j)]
            d=abs(i-j)
            if d==0: v+=x*x+ (2*i+1) - P*Q
            elif d==1: v+=-2*x*sq[max(i,j)]
            elif d==2: v+=sq[max(i,j)]*sq[max(i,j)-1]
            r.append(v)
        rows.append(r)
    M=acb_mat(rows); det=M.det()
    det1=acb_mat([r[:N-1] for r in rows[:N-1]]).det() if N>1 else acb(1)
    rmax=N if c!=0 else 0
    R=acb_mat([[X(r,i) for r in range(rmax+1)] for i in range(N)])
    sol=M.solve(R)
    num=acb(0); cr=arb(1)
    for r in range(rmax+1):
        s=acb(0)
        for i in range(N):
            L=X(r,i)+(P*Q*(phi[i]*psi[r]-phi[r]*psi[i]) if r<i else 0)
            s+=L*sol[i,r]
        num+=cr*s; cr*=c
    return num*det, det1
def E(P,Q,N,c,h,Wmax):
    """E = <sum H D D>/<DD> - <sum H>; trapezoid on x = w - i S/2"""
    S=P+Q; tot=acb(0)
    fac=arb(1)
    for i in range(1,N): fac*=i
    norm=arb(0); cr=arb(1)
    for i in range(N+1): norm+=cr; cr*=c
    n=int(float(Wmax)/float(h.mid()))+1
    parts=[acb(0),acb(0)]
    for j in range(-n,n+1):
        w=arb(fmpq(j))*arb(h)
        x=w-I*S/2
        a,b=integrand(x,P,Q,N,c)
        g=(-(x*x)/2).exp()*h/(2*arb.pi()).sqrt()
        parts[0]+=g*a/(fac*N*norm); parts[1]+=g*b/fac
    return parts
def C(k,N,y,su=True,h=None,Wmax=None,eps=None,verbose=False):
    y=arb(y) if not isinstance(y,arb) else y
    c=arb(-1)/N if su else arb(0)
    uf=float((4*arb.pi()*y).sqrt().mid())
    h=h or arb(1)/max(8,math.ceil((2*(k+1)*uf+15+4*math.sqrt(N))/6)); Wmax=Wmax or 2*math.sqrt(N)+14+(k+1)*uf
    eps=eps or arb(2)**(-(ctx.prec//6))
    u=(4*arb.pi()*y).sqrt()
    tot=acb(0); disc=acb(0)
    for p in range(1,int(k**.5)+1):
        if k%p: continue
        q=k//p; P=u*p; Q=u*q
        al=-arb(2)*(p+q)/(p*q)/(2 if p==q else 1); be=-arb(2)*(p-q)/(p*q)
        e0=E(P,Q,N,c,h,Wmax)
        v=[al*e for e in e0]
        if p!=q:
            e1=E(P*(1+eps),Q*(1-eps),N,c,h,Wmax); e2=E(P*(1-eps),Q*(1+eps),N,c,h,Wmax)
            v=[v[i]+be*(e1[i]-e2[i])/(2*eps) for i in range(2)]
        tot+=v[0]-v[1]; disc+=v[1]
    return (tot,disc) if verbose else tot
