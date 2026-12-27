import numpy as np, itertools, sys
import chk
from chk import even,odd,key,par,sig,triples
EV=[key(d) for d in even]; IDX={k:i for i,k in enumerate(EV)}
XI=[[(sig(odd[i],odd[j]),[IDX[key(odd[i]+odd[j]+odd[k])] for k in range(6) if k not in t]) for i,j in itertools.combinations(t,2)] for t in [triples(d)[0] for d in even]]
def qexp(O11,O12,O22,x,y,f):
    return np.exp(f*1j*np.pi*(np.multiply.outer(O11,x*x)[:,:,None]+np.multiply.outer(O22,y*y)[:,None,:]+2*O12[:,None,None]*np.outer(x,y)[None]))
def ths(O11,O12,O22,N):
    n=np.arange(-N,N+1); out=np.empty((10,len(O11)),complex); cache={}
    for i,(a1,a2,b1,b2) in enumerate(EV):
        x=n+a1/2; y=n+a2/2
        if (a1,a2) not in cache: cache[a1,a2]=qexp(O11,O12,O22,x,y,1)
        out[i]=np.einsum('mij,i,j->m',cache[a1,a2],np.exp(1j*np.pi*x*b1),np.exp(1j*np.pi*y*b2))
    return out
epsL=np.array([0,0,0,1]); alL=np.array([0,0,1,0])
def terms(eps,al):
    r=[]
    for i,d in enumerate(even):
        e=key(d+eps)
        if e in IDX: r.append((sig(al,d),i,IDX[e]))
    return r
TL=terms(epsL,alL); TR=terms(alL,epsL)
PL=[IDX[k] for k in [(0,0,0,0),(0,0,0,1),(0,0,1,0),(0,0,1,1)]]
def sides(T):
    T4=T**4; X=[sum(s*T4[r[0]]*T4[r[1]]*T4[r[2]] for s,r in XI[i]) for i in range(10)]
    psi=-np.prod(T*T,axis=0)/4096.; p=T[PL].prod(axis=0)
    return [sum(s*X[i]*T[i]**2*T[e]**2 for s,i,e in t)*p/psi for t in (TL,TR)]
def lats(O11,O12,O22,N):
    n=np.arange(-N,N+1); E=qexp(O11,O12,O22,n,n,.5); Ec=E.conj()
    i_=1j**(n%4); s_=(-1.)**n; o=np.ones(len(n)); a=b=0
    S=lambda E,f1,f2,p: np.einsum('mij,i,j->m',E,f1*((n%2)==p[0]),f2*((n%2)==p[1]))
    for p in itertools.product([0,1],repeat=2):
        a=a+S(E,i_,o,p)*S(Ec,i_,s_,p); b=b+S(E,s_,i_,p)*S(Ec,o,i_,p)
    return a*b
def Fv(O11,O12,O22,N):
    dY=O11.imag*O22.imag-O12.imag**2
    L,R=sides(ths(O11,O12,O22,N)); return dY*L*np.conj(R)*lats(O11,O12,O22,2*N-1)
# coset reps of Gamma\Sp4(Z): generate by BFS on action on (g,f) twist vectors mod 2
def J(A,B,C,D): return np.block([[A,B],[C,D]]).astype(int)
I2=np.eye(2,dtype=int); Z2=0*I2
gens=[J(I2,np.array(b),Z2,I2) for b in ([[1,0],[0,0]],[[0,0],[0,1]],[[0,1],[1,0]])]+[J(Z2,-I2,I2,Z2),J(np.array([[1,1],[0,1]]),Z2,Z2,np.array([[1,0],[-1,1]])),J(np.array([[0,1],[1,0]]),Z2,Z2,np.array([[0,1],[1,0]]))]
def lab(M): return tuple((M[2:]%2).ravel())    # Gamma: C=0, D=1 mod 2 -> cosets labelled by (C,D) mod 2
def reps():
    seen={lab(np.eye(4,dtype=int)):np.eye(4,dtype=int)}; fr=list(seen.values())
    while fr:
        nw=[]
        for M in fr:
            for g in gens:
                K=M@g; l=lab(K)
                if l not in seen: seen[l]=K; nw.append(K)
        fr=nw
    return list(seen.values())
REPS=reps()
def act(M,O):  # O: M,2,2
    A,B,C,D=M[:2,:2],M[:2,2:],M[2:,:2],M[2:,2:]
    return (A@O+B)@np.linalg.inv(C@O+D)
def total(O,each=False):
    s=[]
    for M in REPS:
        W=act(M,O); w11,w12,w22=W[:,0,0].copy(),W[:,0,1].copy(),W[:,1,1].copy()
        for _ in range(6):   # reduce Y with U=1 mod 2
            k=np.round(w12.imag/w11.imag/2)*2; w22=w22-2*k*w12+k*k*w11; w12=w12-k*w11
            k=np.round(w12.imag/w22.imag/2)*2; w11=w11-2*k*w12+k*k*w22; w12=w12-k*w22
        w11=w11-np.round(w11.real); w12=w12-np.round(w12.real); w22=w22-np.round(w22.real)
        # translate Re into [-1/2,1/2]; reduce Y by U=1 mod 2 (in Gamma)
        lam=(w11+w22).imag/2-np.sqrt(((w11-w22).imag/2)**2+w12.imag**2); r=np.zeros(len(O),complex)
        for N,lo,hi in ((4,.55,1e9),(7,.2,.55),(12,.07,.2),(20,.025,.07),(34,0,.025)):
            k=(lam>=lo)&(lam<hi)
            if k.any(): r[k]=Fv(w11[k],w12[k],w22[k],N)
        s.append(r)
    s=np.array(s); return s if each else s.sum(0)
Slist=[np.array([[a,b],[b,c]]) for a in(-1,0,1) for b in (-1,0,1) for c in (-1,0,1)]
def sample(M,rng):
    y0=np.sqrt(3)/2; y1=y0*rng.random(M)**(-1/3); y2=y1*rng.random(M)**-.5; y12=rng.random(M)*y1/2
    x=rng.random((M,3))-.5
    # density: (3 y0^3 y1^-4)(2 y1^2 y2^-3)(2/y1); region y12>=0 
    w=1/((3*y0**3*y1**-4)*(2*y1**2*y2**-3)*(2/y1))/(y1*y2-y12**2)**3
    O=np.empty((M,2,2),complex); O[:,0,0]=x[:,0]+1j*y1;O[:,1,1]=x[:,1]+1j*y2;O[:,0,1]=O[:,1,0]=x[:,2]+1j*y12
    ok=(abs(O[:,0,0])>=1)&(abs(O[:,1,1])>=1)
    for sgn in(-1,0,1): ok&=abs(O[:,0,0]+O[:,1,1]-2*O[:,0,1]+sgn)>=1
    for S in Slist: ok&=abs(np.linalg.det(O+S))>=1
    return O,w*ok,ok
if __name__=='__main__':
    print(len(REPS)); rng=np.random.default_rng(1)
    O,w,ok=sample(200000,rng); print('vol',w.mean(),w.std()/len(w)**.5,'pi^3/270',np.pi**3/270)
    from full import F
    Ot=np.array([[[.13+1.1j,.21+.17j],[.21+.17j,-.2+1.3j]]]); print(Fv(Ot[:,0,0],Ot[:,0,1],Ot[:,1,1],8),F(Ot[0]))
    import time;t=time.time()
    a=total(Ot); print('total',a,time.time()-t)
    # invariance of full sum
    for M in gens: print(total(act(M,Ot))/a)
