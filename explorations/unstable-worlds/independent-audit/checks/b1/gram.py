"""Exact 12x12 Gram matrices of (K M) and K on the constraint surface, odd sector, in an S3-covariant basis,
as elements of Q[y,z]/z^N  (e1=1,e2=y,e3=z), hence of Q(m).  Output gram.pkl"""
import pickle
from flint import fmpq_mpoly_ctx, fmpq, Ordering
from exact import ctx,g,a_,i_,b_,red,ONE,ZERO
D=pickle.load(open('exact.pkl','rb'))
P=lambda d: ctx.from_dict(d)
M=[[P(x) for x in r] for r in D['M']];K=[[P(x) for x in r] for r in D['K']];C=[[P(x) for x in r] for k,r in D['C']];S=P(D['S'])/24
Q=fmpq
def dd(v): return [v[(i+1)%3]-v[(i+2)%3] for i in range(3)]
a=list(a_);b=list(b_);x=[b[i]*i_[i] for i in range(3)]
nn=a[0]**2+a[1]**2+a[2]**2
o=[ONE]*3;z0=[ZERO]*3
def vec(tau=z0,p=z0,s=z0,dl=ZERO,psi=z0):
    """psi_i=|a|^2*psi'_i with psi' given"""
    w=[psi[i]*i_[i] for i in range(3)]            # w/|a|^2
    Dv=[dl*a[0]+a[1]*w[2]-a[2]*w[1],dl*a[1]+a[2]*w[0]-a[0]*w[2],dl*a[2]+a[0]*w[1]-a[1]*w[0]]
    psi=[nn*t for t in psi]
    dp=[s[i]+Dv[i]/2 for i in range(3)];dm=[s[i]-Dv[i]/2 for i in range(3)]
    R=[]
    for i in range(3):
        j,k=(i+1)%3,(i+2)%3
        R.append((tau[k]-tau[j])/3+2*((p[i]-p[k])*i_[j]-(p[i]-p[j])*i_[k])+a[i]*(x[k]*dp[j]+x[j]*dm[k]))
    sR=R[0]+R[1]+R[2];sig=[-(R[i]/2+sR/6) for i in range(3)]
    v=[ZERO]*28
    r=[(2,-1),(-1,2),(-1,-1)];H=[(0,1),(6,7),(10,11)]
    for i in range(3):
        j=(i+1)%3;(p1,q1),(p2,q2)=r[i],r[j];det=p1*q2-p2*q1
        A,B=sig[i],(tau[i]-sig[i])/2     # r_i(X)=A, r_j(X)=B
        v[H[i][0]]=a[i]*(A*q2-B*q1)/det; v[H[i][1]]=a[i]*(p1*B-p2*A)/det
    v[9],v[5],v[3]=p[0],p[1],p[2]
    for (i,j),n in {(1,3):14,(2,1):16,(3,2):26}.items(): v[n]=a[i-1]*a[j-1]*dp[i-1]
    for (i,j),n in {(1,2):12,(3,1):22,(2,3):24}.items(): v[n]=a[i-1]*a[j-1]*dm[i-1]
    v[18]=(2*psi[0]+psi[1])/3;v[19]=(psi[0]+2*psi[1])/3
    return [red(t) for t in v]
e3=a[0]*a[1]*a[2]
FE={'t1':dict(tau=o),'ta':dict(tau=a),'taa':dict(tau=[t*t for t in a]),
 'p1':dict(p=o),'pa':dict(p=a),'paa':dict(p=[t*t for t in a]),
 'sb':dict(s=dd(b)),'sab':dict(s=dd([a[i]*b[i] for i in range(3)])),'sadb':dict(s=[a[i]*dd(b)[i] for i in range(3)]),
 'd':dict(dl=a[0]*b[0]+a[1]*b[1]+a[2]*b[2]),
 'qb':dict(psi=dd(b)),'qx':dict(psi=[t*e3 for t in dd(x)])}
names=list(FE)
# ---- reduction to Q[y,z]: ring in a2,a3,y,z
R4=fmpq_mpoly_ctx.get(('a2','a3','y','z'),Ordering.lex);A2,A3,Y,Z=R4.gens();A1=1-A2-A3
AA=(A1,A2,A3)
def nf(p):
    """normal form modulo a3^3-a3^2+y a3 -z, a2^2+a2a3+a3^2-a2-a3+y"""
    while True:
        ch=False;o=R4.constant(0);hi={}
        d=p.to_dict();lo={};h3={};h2={}
        for (e2,e3_,ey,ez),c in d.items():
            if e2>=2: h2[(e2-2,e3_,ey,ez)]=c
            elif e3_>=3: h3[(e2,e3_-3,ey,ez)]=c
            else: lo[(e2,e3_,ey,ez)]=c
        if not h2 and not h3: return p
        p=R4.from_dict(lo)
        if h2: p+=R4.from_dict(h2)*(-A2*A3-A3**2+A2+A3-Y)
        if h3: p+=R4.from_dict(h3)*(A3**2-Y*A3+Z)
pw={}
def mono(e1,e2,e3_):
    k=(e1,e2,e3_)
    if k not in pw:
        if e1>0: r=nf(mono(e1-1,e2,e3_)*A1)
        elif e2>0: r=nf(mono(e1,e2-1,e3_)*A2)
        elif e3_>0: r=nf(mono(e1,e2,e3_-1)*A3)
        else: r=R4.constant(1)
        pw[k]=r
    return pw[k]
u=[]
for i in range(3):
    j,k=(i+1)%3,(i+2)%3
    u.append(nf(AA[i]**2*(-5*AA[i]**2+AA[j]**2+AA[k]**2+12*AA[i]*(AA[j]+AA[k])-6*AA[j]*AA[k])))
bb={}  # beta_i beta_j * z
for i in range(3):
    j,k=(i+1)%3,(i+2)%3
    bb[(i,i)]=u[i]*Q(2,3); t=(u[i]-u[j]-u[k])*Q(1,3); bb[(j,k)]=t;bb[(k,j)]=t
def reduce(p,strict=True):
    """return (poly in y,z , N): p = poly/z^N"""
    groups={}
    for e,c in p.to_dict().items():
        e=[int(t) for t in e]; n=sum(e[3:6])
        A=(e[0]+e[4]+e[5],e[1]+e[3]+e[5],e[2]+e[3]+e[4]); mm=min(A);A=tuple(t-mm for t in A)
        bs=tuple(e[6:9]); assert sum(bs)%2==0
        N=n-mm+sum(bs)//2
        groups.setdefault((bs,N),{}); G=groups[(bs,N)]; G[A]=G.get(A,0)+c
    Nm=max([0]+[N for _,N in groups])
    tot=R4.constant(0)
    for (bs,N),G in groups.items():
        t=R4.constant(0)
        for A,c in G.items(): t+=mono(*A)*c
        l=[i for i in range(3) for _ in range(bs[i])]
        for q in range(0,len(l),2): t=nf(t*bb[(l[q],l[q+1])])
        tot+=t*Z**(Nm-N)
    tot=nf(tot)
    while Nm>0 and all(e[3]>0 for e in tot.to_dict()):
        tot=R4.from_dict({(e[0],e[1],e[2],e[3]-1):c for e,c in tot.to_dict().items()});Nm-=1
    return tot,Nm
from flint import fmpq_poly
mm=fmpq_poly([0,1])
Yn=(mm**2-4*mm+103);Yd=3*(mm**2+128)
Zn=(mm-14)*(7*mm**2-88*mm+346);Zd=162*(mm-8)*(mm**2+128)
class RF:
    def __init__(s,n,d=fmpq_poly([1])):
        g_=n.gcd(d); n=n//g_;d=d//g_; l=d[d.degree()]; s.n=n/l;s.d=d/l
    def __call__(s,x): return s.n(x)/s.d(x)
def tom(t,N,w=(0,0)):
    """substitute y(m),z(m) in the part of t with a2^w0 a3^w1, divide by z^N"""
    it=[(int(e[2]),int(e[3]),c) for e,c in t.to_dict().items() if (int(e[0]),int(e[1]))==w]
    if not it: return RF(fmpq_poly([0]))
    I=max(i for i,_,_ in it);J=max(j for _,j,_ in it)
    n=fmpq_poly([0])
    for i,j,c in it: n+=Yn**i*Yd**(I-i)*Zn**j*Zd**(J-j)*c
    # /z^N = Zd^N/Zn^N
    return RF(n*Zd**N,Yd**I*Zd**J*Zn**N)
def sym_m(p):
    t,N=reduce(p)
    for w in {(int(e[0]),int(e[1])) for e in t.to_dict()}:
        if w!=(0,0): assert tom(t,0,w).n==0,'not symmetric on curve'
    return tom(t,N)
def redbeta0(p):
    """zero modulo b1+b2+b3=0 ?"""
    q={}
    return red(p.compose(*g[:8],-b_[0]-b_[1],ctx=ctx))==0
if __name__=="__main__":
    VV={n:vec(**k) for n,k in FE.items()}
    for n,v in VV.items():
        for r in C:
            s=red(sum((r[i]*v[i] for i in range(28)),ZERO)); assert s==0 or redbeta0(s),(n,s)
    print('constraints hold identically (mod sum beta=0)')
    out={}
    KM=lambda v:[red(sum((M[i][j]*v[j] for j in range(28) if v[j]!=0),ZERO)) for i in range(28)]
    MV={n:KM(v) for n,v in VV.items()}
    Kd=[(i,j) for i in range(28) for j in range(28) if K[i][j]!=0]
    for w,U in (('V',MV),('K',VV)):
        for i,n in enumerate(names):
            for j,k in enumerate(names):
                if w=='K' and j<i: continue
                p=red(sum((VV[n][r]*K[r][s]*U[k][s] for r,s in Kd),ZERO))
                r=sym_m(p); out[w,n,k]=([str(c) for c in r.n],[str(c) for c in r.d])
        print(w,flush=True)
    for i,n in enumerate(names):
        for j,k in enumerate(names):
            assert out['V',n,k]==out['V',k,n]
            if j<i: out['K',n,k]=out['K',k,n]
    print('V symmetric exactly on the curve')
    r=sym_m(red(S)); out['S']=([str(c) for c in r.n],[str(c) for c in r.d]);print('S=',r.n.factor(),r.d.factor())
    pickle.dump((names,out),open('gram.pkl','wb'))
