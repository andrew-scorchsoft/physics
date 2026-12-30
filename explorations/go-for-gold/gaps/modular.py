"""Second, independent method (level-matched classes, lam=1): multiplicities of light states in the g^j-twisted sectors from modular transformations
of the untwisted traces, with no twisted-state bookkeeping.  Checks: all multiplicities must come out as non-negative integers.
usage: modular.py reps.npz shape norm_cutoff sectors(comma list; closed under what you need)"""
import sys, cmath
from kfull import *
q=sys.argv[2];m=next(x for x in shapes if name(x)==q);inf=info(m);N=inf['N'];assert inf['lam']==1
T=R[q].astype(object);I24=np.eye(24,dtype=object)
BI=intker(T-I24);GI=BI@Gr@BI.T;r=len(BI);GIi=np.array(frac_inv(GI),dtype=object)
sm=pari.matsnf(pm(GI),1);V,S=np_(sm[1]),np_(sm[2]);s=[abs(int(S[i,i])) for i in range(r)]
cls=lambda y:tuple(int(t)%k for t,k in zip(y@V,s));Vi=np.array(frac_inv(V),dtype=object)
allg=list(itertools.product(*[range(k) for k in s]));ix={g:i for i,g in enumerate(allg)};nD=len(allg)
Y=np.array(allg,dtype=object)@Vi;L=N                      # q(gamma) in Z/N here
B=(Y@GIi@Y.T);qv=np.array([B[i,i]/2 for i in range(nD)],dtype=object)
qx=np.array([float(x%1) for x in qv]);Bx=np.array([[float(x%1) for x in row] for row in B])
rT=np.exp(2j*np.pi*qx);rS=np.exp(-2j*np.pi*Bx)/np.sqrt(nD)
def eta(t): 
    x=cmath.exp(2j*cmath.pi*t);p=cmath.exp(2j*cmath.pi*t/24);k=1;xn=x
    while abs(xn)>1e-18: p*=1-xn;xn*=x
    return p
def reduce_eta(t):       # eta at small Im via modular moves (phase safe because we use exact multiplier recursion)
    f=1
    while t.imag<0.4:
        n=round(t.real);
        if n: t-=n;f*=cmath.exp(2j*cmath.pi*n/24)
        if abs(t)<1: f*=1/cmath.sqrt(-1j*t);t=-1/t        # eta(-1/t)=sqrt(-i t) eta(t)
        else: break
    return f*eta(t)
def etag(md,t):
    p=1
    for a,c in md.items(): p*=reduce_eta(a*t)**c
    return p
data={}
JS=[int(x) for x in sys.argv[4].split(',')]
for e in [t for t in range(1,N) if N%t==0 and any(j%t==0 for j in JS)]:
    P=I24
    for _ in range(e):P=P@T
    Md=intker(P-I24);K=intker(Md@Gr@BI.T);K=K@Md if len(K) else None
    md=powshape(m,e)
    if K is None: data[e]=(md,None);continue
    # theta over projections of Md (vectors of Leech fixed by g^e): p -> (gamma, p_perp norm). enumerate p_perp in (dual of K)-type lattice = image of Md
    C=Md@Gr@K.T;H=pari.mathnf(pm(C).mattranspose(),1);Hm,Um=np_(H[0]),np_(H[1]);W=Um[:,-len(K):].T   # rows: Md combos giving basis Hm of image
    GKi=pm(K@Gr@K.T)**-1;Zb=W@C;Gz=pm(Zb)*GKi*pm(Zb).mattranspose();den=int(Gz.denominator())
    ker=intker(C);A={tuple([0]*r)};gens=[cls(x@Md@Gr@BI.T) for x in ker];fr=set(A)
    while fr:
        fr={tuple((x+y)%k for x,y,k in zip(a,g,s)) for a in fr for g in gens}-A;A|=fr
    assert A=={tuple([0]*r)}
    cut=int(sys.argv[3])
    M=np_(pari.qfminim(Gz*den,cut*den,pari('10^7'),2)[2]).T;Gd=np_(Gz*den)
    cnt={};
    lab=[ix[cls(z@W@Md@Gr@BI.T)] for z in M];lab2=[ix[cls(-(z@W@Md@Gr@BI.T))] for z in M];nn=[int(z@Gd@z) for z in M]
    eps=lambda z:1
    for l1,l2,n in zip(lab,lab2,nn):
        for l in (l1,l2): cnt[(l,n)]=cnt.get((l,n),0)+1
    cnt[(ix[tuple([0]*r)],0)]=1;data[e]=(md,[(l,n/(2*den),c) for (l,n),c in cnt.items()])
    print('e',e,'rank K',len(K),'vectors',2*len(M),flush=True)
def T0(e,t):
    md,th=data[e];v=np.zeros(nD,complex);h=etag(md,t)
    if th is None: v[ix[tuple([0]*r)]]=1/h;return v
    for l,x,c in th: v[l]+=c*cmath.exp(2j*cmath.pi*t*x)
    return v/h
def word(c,d):           # M with bottom row (c,d) as product of moves; returns list ('T',n)/('S')
    # find a,b
    def eg(a,b): 
        if b==0:return (1,0) if a>0 else (-1,0)
        x,y=eg(b,a%b);return (y,x-(a//b)*y)
    x,y=eg(c,d);assert c*x+d*y==1
    a,b=y,-x;w=[]
    while c:
        n=a//c;w.append(('T',n));a-=n*c;b-=n*d;w.append(('S',0));a,b,c,d=c,d,-a,-b     # M = T^n S M'
        if c<0:a,b,c,d=-a,-b,-c,-d
    if d<0:a,b,d=-a,-b,-d
    w.append(('T',b));return w
def sector(j,i,t):
    e=gcd(gcd(j,i),N);c,d=j//e,i//e
    # need gcd(c,d)=1: shift i by multiples of N
    ii=min((i+N*h for h in range(-9,10) if gcd(j//e,abs(i+N*h)//e)==1),key=abs)
    c,d=j//e,ii//e;w=word(c,d)
    pts=[t];  # points after applying suffixes
    for op,n in reversed(w): pts.append(pts[-1]+n if op=='T' else -1/pts[-1])
    v=T0(e,pts[-1]);k=len(pts)-1
    for op,n in w:          # Theta(op x)=rho Theta(x) => T(x)=rho^T T(op x)
        k-=1;x=pts[k]
        if op=='T': v=v*rT**n
        else: v=(-1j*x)**(r//2)*(rS.T@v)
    return v
K=8;y0=0.8
light={}
worst=0
import time
xs=np.arange(K)/K;qf_=[x%1 for x in qv];Nq=[int(x*N) if (x*N).denominator==1 else None for x in qf_];assert None not in Nq
Nq=np.array(Nq)
for j in JS:
    vals=np.array([[sector(j,i,complex(x,y0)) for i in range(N)] for x in xs])
    Fa=np.fft.fft(vals,axis=1)/N
    for a in range(N):
        dl=((j*a-Nq)%N)/N
        for D,ok in ((dl-1,np.ones(nD,bool)),(dl,dl==0)):
            ph=np.exp(-2j*np.pi*D[None,:]*xs[:,None]);z=(Fa[:,a,:]*ph).mean(axis=0)*np.exp(2*np.pi*D*y0)
            worst=max(worst,np.abs(z-np.round(z.real))[ok].max(initial=0));assert (z.real[ok]>-1e-2).all(),(j,a,z.real[ok].min())
            for g in np.nonzero(ok&(np.round(z.real)>0))[0]: light[(j,a,int(g))]=int(round(z[g].real))
print(q,'max distance of a multiplicity from an integer',worst)
# class (j,y,gamma): Q^2/2=jy/N+q ; Delta=-Q^2/2 -> with a=-y
fail=[0,0]
for k in [t for t in range(1,N) if N%t==0]:
    bad=nb=None
    for j in range(1,N):
        if (k*j)%N not in JS: continue
        for y in range(N):
            for gi,g in enumerate(allg):
                kg=ix[tuple((k*t)%u for t,u in zip(g,s))];L=light.get(((k*j)%N,(-k*y)%N,kg)) 
                if k==1: fail[0]+=1;fail[1]+=not L
                if not L:
                    bad=bad or (j,y,g)
                    if (F(j*y,N)+qv[gi])%1==0: nb=nb or (j,y,g)
    print(' k',k,'twisted sectors: witness',bad,' BPS witness',nb)
print(' failing fraction over twisted-sector classes',fail[1]/fail[0])
