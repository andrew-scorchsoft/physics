"""Brute-force fixed-point sum for d_m^2 Z_k at m=0 with det-type source insertion.
Conventions: a real; eps1=1+d, eps2=1-d enter as i*eps (as in BGW 6.13: a_l -> a_l+i ...).
chi = a_u + i[(al-1)eps1+(be-1)eps2].  Source alphabet: A_Y = {a_u} - sum_s [chi + (chi+i eps) - (chi+i eps1) - (chi+i eps2)]
so p_J[A_Y]=O_{J,Y} of Fucito et al (2.31).  e_n[A_Y] from Newton identities."""
from mpmath import mp, mpf, mpc
import itertools
def partitions(n, m=None):
    if m is None: m=n
    if n==0: yield (); return
    for i in range(min(n,m),0,-1):
        for r in partitions(n-i,i): yield (i,)+r
def tuples(k,N):
    if N==1:
        for p in partitions(k): yield (p,)
        return
    for j in range(k+1):
        for p in partitions(j):
            for r in tuples(k-j,N-1): yield (p,)+r
def conj(Y): return tuple(sum(1 for r in Y if r>j) for j in range(Y[0])) if Y else ()
def esym(p,n):
    e=[mpc(1)]
    for m in range(1,n+1):
        e.append(sum((-1)**(i-1)*e[m-i]*p[i] for i in range(1,m+1))/m)
    return e
def dm2Z(a,Y,d):
    """d_m^2 Z_Y at m=0, generic d.  Pairs of weights (w,eps-w): factor (A^2+m^2)/(A^2-eps^2/4), A=w-eps/2, w in units with a->i a"""
    e1=1+d;e2=1-d;N=len(a)
    YT=[conj(y) for y in Y]
    fac=[]
    # one member of each pair: E(a_uv,Y_u,Y_v,s), s in Y_u for all ordered (u,v)  (the t-product gives eps-E)
    for u in range(N):
        for v in range(N):
            for al,row in enumerate(Y[u]):        # al index along eps1 direction; row length along eps2
                for be in range(row):
                    # leg (eps2 dir) in Y_u ; arm (eps1 dir) in Y_v
                    leg=Y[u][al]-be-1
                    col=YT[v][be] if be<len(YT[v]) else 0
                    arm=col-al-1
                    w=1j*(a[u]-a[v])*(1) + 0
                    E= w - 0
                    fac.append((u,v,E,arm,leg))
    As=[]
    for (u,v,E,arm,leg) in fac:
        As.append(SGN*E - e1*arm + e2*(leg+1) - 1)   # eps/2 = 1
    num=mpc(1);S=mpc(0)
    for A in As: num*= A*A/(A*A-1)
    for A in As: S+=1/(A*A)
    return 2*num*S
SGN=1
def brute(a,k,d,nmax,W=None):
    """returns list over n=0..nmax of sum_Y d_m^2 Z_Y * e_n[A_Y]"""
    N=len(a);e1=1+d;e2=1-d;tot=[mpc(0)]*(nmax+1)
    for Y in tuples(k,N):
        z=dm2Z(a,Y,d)
        p=[0]+[sum(mpc(x)**J for x in a) for J in range(1,nmax+1)]
        for u in range(N):
            for al,row in enumerate(Y[u]):
                for be in range(row):
                    c=a[u]+1j*(al*e1+be*e2)
                    for J in range(1,nmax+1):
                        p[J]-= c**J+(c+2j)**J-(c+1j*e1)**J-(c+1j*e2)**J
        e=esym(p,nmax)
        for n in range(nmax+1): tot[n]+=z*e[n]
    return tot
def poly_from(roots):
    # coefficients of prod (1+ r t), as list in t
    c=[mpc(1)]
    for r in roots:
        c=[ (c[i] if i<len(c) else 0)+(c[i-1]*r if i>0 else 0) for i in range(len(c)+1)]
    return c
def eA(a,l,P,Q,nmax):
    """e_n of alphabet a - {a_l} - {a_l+i(P+Q)} + {a_l+iP} + {a_l+iQ}"""
    num=poly_from([x for j,x in enumerate(a) if j!=l]+[a[l]+1j*P,a[l]+1j*Q])
    b=a[l]+1j*(P+Q)
    out=[];
    for n in range(nmax+1):
        v=(num[n] if n<len(num) else 0)-(b*out[n-1] if n>0 else 0); out.append(v)
    return out
def Hl(a,l,P,Q,nmax):
    r=mpc(1)
    for j in range(len(a)):
        if j!=l:
            x=a[l]-a[j]; r*=(x+1j*P)*(x+1j*Q)/(x*(x+1j*(P+Q)))
    return [r*v for v in eA(a,l,P,Q,nmax)]
def reduced(a,k,nmax):
    """conjectured round-sphere result: sum over unordered p<=q, pq=k"""
    tot=[mpc(0)]*(nmax+1)
    h=mpf(10)**(-mp.dps//3)
    for p in range(1,k+1):
        if k%p or p*p>k: continue
        q=k//p
        for l in range(len(a)):
            H=Hl(a,l,mpf(p),mpf(q),nmax)
            al=-mpf(2)*(p+q)/(p*q)/(2 if p==q else 1)
            be=-mpf(2)*(p-q)/(p*q)
            Hp=Hl(a,l,p*(1+h),q*(1-h),nmax); Hm=Hl(a,l,p*(1-h),q*(1+h),nmax)
            for n in range(nmax+1):
                tot[n]+=al*H[n]+be*(Hp[n]-Hm[n])/(2*h)
    return tot
