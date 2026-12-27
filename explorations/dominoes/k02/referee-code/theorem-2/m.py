import numpy as np
pi=np.pi
# Direct, from log theta_0 products: R' obtained WITHOUT the tail series:
# d/dx log theta0 = poly' - R'  =>  R' = poly' - dlogtheta0
def dlogth(x,om):
    q=np.exp(2j*pi*om); z=np.exp(2j*pi*x); s=0
    K=int(40/(2*pi*om.imag))+8
    for k in range(K):
        a=z*q**k; b=q**(k+1)/z
        s=s-2j*pi*a/(1-a)+2j*pi*b/(1-b)
    return s
def Rp(x,om):   # x complex array; {x}_om with a not integer
    b=x.imag/om.imag; a=x.real-b*om.real; f=x-np.floor(a)
    return 1j*pi/om*(1-2*f)+1j*pi-dlogth(x,om)
def grid(T,N):
    i=np.arange(1,N+1)
    return {'A':((N+1-2*i)/(2*N),N),'B':((2*N+1-2*i)/(2*(2*N-1)),2*N-1),'C':((N+1-i)/(2*(N+1)),2*(N+1)),'D':((N-i)/(2*N-2),2*N-2)}[T]
def Fprime(nodes,weights,om,eta):
    """nodes [(type,N)], weights: iterable of (vec-spec, Delta): explicit weights as (idx,coef) pairs arrays"""
    xs=[grid(*n) for n in nodes]; off=np.cumsum([0]+[n[1] for n in nodes]); n=off[-1]
    x=np.concatenate([g[0] for g in xs]); pre=np.concatenate([np.full(nd[1],eta*om/(2j*pi*g[1])) for nd,g in zip(nodes,xs)])
    M=np.zeros((n,n),complex)
    for W,D in weights:       # W: integer matrix (#weights, n)
        r=Rp(om*(W@x)+D,om); M+=W.T@(r[:,None]*W)
    F=np.eye(n)+pre[:,None]*M
    # restrict to mean-zero on A nodes and project
    P=np.eye(n)
    for k,nd in enumerate(nodes):
        if nd[0]=='A': s=slice(off[k],off[k+1]); P[s,s]-=1/nd[1]
    return P@F@P+(np.eye(n)-P), P
def E(n,i): v=np.zeros(n); v[i]=1; return v
def wts(nodes,kind,a,b=None):
    off=np.cumsum([0]+[n[1] for n in nodes]); n=off[-1]; T,N=nodes[a]; I=np.eye(n); ea=I[off[a]:off[a+1]]; W=[]
    if kind=='adj':
        if T=='A': W=[ea[j]-ea[k] for j in range(N) for k in range(N)]
        else:
            for j in range(N):
                for k in range(j):
                    W+=[ea[j]+ea[k],ea[j]-ea[k],-ea[j]+ea[k],-ea[j]-ea[k]]
                if T=='B': W+=[ea[j],-ea[j]]
                if T=='C': W+=[2*ea[j],-2*ea[j]]
    if kind=='bif': # fund a x antifund b
        eb=I[off[b]:off[b+1]]; W=[u-w for u in ea for w in eb]
    if kind in('asym','sym'): W=[ea[j]+ea[k] for j in range(N) for k in range(j+(kind=='sym'))]
    if kind=='fund': W=list(ea)
    if kind=='bifv': # fund of A node a, vector of BCD node b
        eb=I[off[b]:off[b+1]]; W=[u+s*w for u in ea for w in eb for s in(1,-1)]+([u for u in ea] if nodes[b][0]=='B' else [])
    return np.array(W)
inv=lambda F,P: np.abs(np.linalg.inv(F)@P).sum(1).max()
