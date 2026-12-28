"""Referee's checks on Theorem 5 of THEOREM.md. See KEPT-REVIEW.md. About a minute."""
import numpy as np
from math import comb,sqrt
rng=np.random.default_rng(11)
cn=lambda *s:rng.normal(size=s)+1j*rng.normal(size=s)
def ru(d,s):
    A=cn(d,d);w,v=np.linalg.eigh((A+A.conj().T)/2);return (v*np.exp(-1j*s*w))@v.conj().T
def rootc(G):
    w,v=np.linalg.eigh(G);return ((v*np.sqrt(w.clip(0)))@v.conj().T).diagonal().real.min()

# 1. Pure records: smallest <xi_i|e_i> =: c. Claim 1-c^2 <= 2(1-c) <= (m-1)B^2, including singular and large-overlap Gram matrices.
r=0
for t in range(20000):
    m=rng.integers(2,7);d=rng.integers(1,m+3);X=cn(d,m)*rng.choice([1,.1],size=(d,m))
    if rng.random()<.5:X=np.vstack([X*10**rng.uniform(-3,0),np.eye(m)])
    X/=np.linalg.norm(X,axis=0);G=X.conj().T@X;B=abs(G-np.eye(m)).max();r=max(r,2*(1-rootc(G))/((m-1)*B*B)) if B>1e-4 else r   # below that, rounding
print("1. max 2(1-c)/((m-1)B^2) =",round(r,4))

# 2. Whole circuits. Fragments have sectors j (the reading) times junk; xi_i misread with chance eps_i; later disturbance;
#    some events are projectors that act on an EARLIER fragment. Claims, with Q the change rate seen in the REAL watched run:
#    D(real unwatched, real watched)<=sqrt(WQ)+Q/2,  D(real watched, ideal watched)<=sqrt(sum eps).
def op(M,dims,q):   # embed M acting on factors q
    n=len(dims);rest=[i for i in range(n) if i not in q];o=list(q)+rest
    K=np.kron(M,np.eye(int(np.prod([dims[i] for i in rest]))))
    sh=[dims[i] for i in o];inv=np.argsort(o)
    return K.reshape(sh+sh).transpose(list(inv)+[n+i for i in inv]).reshape(K.shape)
td=lambda a:abs(np.linalg.eigvalsh(a)).sum()/2
R=np.zeros(3);n2=0
for t in range(150):
    m=2;L=int(rng.integers(1,4));dS=3;f=4;D=dS
    psi=cn(dS);psi/=np.linalg.norm(psi);rho=np.outer(psi,psi.conj());real=rho;rw=rho;iw=rho;un=rho;W=0;S=0;dims=[dS]
    size=10**rng.uniform(-2,0);dist=10**rng.uniform(-2.5,0)*(rng.random()<.8)
    def pin(x):       # read every record's sector
        n=len(dims);lab=np.zeros(1,int)
        for k,dd in enumerate(dims): lab=(lab[:,None]*(m if k else 1)+(np.arange(dd)//2 if k else np.zeros(dd,int))[None]).ravel()
        return x*(lab[:,None]==lab[None])
    for k in range(L):
        U=op(ru(dS,2),dims,[0]);real,rw,iw,un=[U@x@U.conj().T for x in(real,rw,iw,un)]
        if k and rng.random()<.4:   # event is a projector on system and fragment 1, off-diagonal in its reading
            P=ru(dS*f,3)[:,:dS*f//2];P=P@P.conj().T;P0=op(P,dims,[0,1]);W+=m-1
        else: P=ru(dS,3)[:,:1];P0=op(P@P.conj().T,dims,[0])
        Ps=[P0,np.eye(len(P0))-P0]
        xi=[];e=[];ep=[]
        for i in range(m):
            v=size*cn(f);v[2*i:2*i+2]+=cn(2);v/=np.linalg.norm(v)
            if np.linalg.norm(v[2*i:2*i+2])**2<.05: v=np.eye(f)[2*i]+0j
            w=np.zeros(f,complex);w[2*i:2*i+2]=v[2*i:2*i+2];nw=np.linalg.norm(w);xi.append(v);e.append(w/nw);ep.append(1-nw**2)
        S+=max(ep)
        V=sum(np.kron(P,x[:,None]) for P,x in zip(Ps,xi));Vi=sum(np.kron(P,x[:,None]) for P,x in zip(Ps,e))
        old=dims[:];dims.append(f)
        lab=np.zeros(1,int)
        for q,dd in enumerate(old): lab=(lab[:,None]*(m if q else 1)+(np.arange(dd)//2 if q else np.zeros(dd,int))[None]).ravel()
        same=np.kron((lab[:,None]==lab[None]).astype(float),np.ones((f,1)))   # V with old records unchanged
        real=V@real@V.conj().T;rw=pin(V@rw@V.conj().T);iw=pin(Vi@iw@Vi.conj().T);un=pin((V*same)@un@(V*same).conj().T)
        j=int(rng.integers(1,k+2));g=ru(dS*f,dist);Gt=op(g,dims,[0,j]);W+=(m-1)*(dist>0)
        s=np.arange(f)//2;gb=g*np.kron(np.ones((dS,dS)),(s[:,None]==s[None]));Gb=op(gb,dims,[0,j])
        real=Gt@real@Gt.conj().T;rw=pin(Gt@rw@Gt.conj().T);iw=pin(Gt@iw@Gt.conj().T);un=pin(Gb@un@Gb.conj().T)
    Q=max(0,1-np.trace(un).real);a=td(pin(real)-rw);b=td(rw-iw);c=td(pin(real)-iw)
    A=sqrt(W*Q)+Q/2;T=sqrt(S)
    R=np.maximum(R,[a/A if A>1e-9 else (a>1e-9)*9,b/T,c/(A+T)])
print("2. worst ratios: unwatched/watched, watched/ideal, total =",R.round(4))

# 3. L fresh |+> qubits, two-outcome records with overlap B, fragments ignored. X-readings are +1 with chance (1+B)/2, not 1/2.
print("3. L, B, TV sum-rule violation, violation/(sqrt(L)B), exact pure distance/(sqrt(L)B), published bound, violation/published bound")
for L in(1,4,16,64,256,1024):
    B=.1/sqrt(L);lg=lambda p:np.array([float(comb(L,k)/2**L)*(2*p)**k*(2-2*p)**(L-k) for k in range(L+1)])
    tv=abs(lg((1+B)/2)-lg(.5)).sum()/2;c2=(1+sqrt(1-B*B))/2
    print("  ",L,round(B,5),round(tv,5),round(tv/(sqrt(L)*B),4),round(sqrt(1-c2**L)/(sqrt(L)*B),4),round(L*B,3),round(tv/(L*B),4))

# 4. F08's flag: project the word register on the uniform vector, write the flag, read all at the end. Strasberg's quantities.
print("4. n, word error, sum-rule violation, BC, his (39) first form")
for n in range(1,9):
    d=2**n;u=np.ones(d)/sqrt(d);P=np.outer(u,u);K=np.stack([np.eye(d)-P,P])       # K[flag,word,x]
    err=1-(K[:,0,0]**2).sum();viol=abs((K@u)**2@np.ones(d)-(K**2).sum((1,2))/d).sum()/2;bc=abs(K[:,:,0]*K[:,:,1]).sum()
    print("  ",n,round(err,5),round(viol,5),round(bc,5),round((d-1)*bc/2,4))

# 5. Separate fragments left alone: his (39) with product overlaps gives ((1+(m-1)B)^L-1)/2 at once.
print("5. L=20,m=3,B=.001: product form of (39)",round(((1+.002)**20-1)/2,5)," quadrature",round(sqrt(20*2)*.001,5)," published",20*2*.001)

# 6. Sum rule for all other systems when L events with random overlaps are undone by perfect dephasing. Fragments ignored.
w=[0,0]
for t in range(3000):
    m=int(rng.integers(2,4));L=int(rng.integers(1,9));d=2*m;v=cn(d,2);a=v.reshape(-1);a/=np.linalg.norm(a);a=np.outer(a,a.conj());b=a;s=0;p=1
    ev=np.arange(d)//2;K=10**rng.uniform(-3,-.2)
    for k in range(L):
        U=np.kron(ru(d,2),np.eye(2));X=np.eye(m)+K*cn(m,m);X/=np.linalg.norm(X,axis=0);G=X.conj().T@X;B=abs(G-np.eye(m)).max();s+=(m-1)*B*B;p*=1+(m-1)*B
        one=np.ones((2,2));a=(U@a@U.conj().T)*np.kron(G[ev][:,ev],one);b=(U@b@U.conj().T)*np.kron(ev[:,None]==ev[None],one)
    D=td(a-b);w=[max(w[0],D/sqrt(s)),max(w[1],D/((p-1)/2))]
print("6. sum-rule violation / quadrature bound, / product form of (39): worst",np.round(w,4))
