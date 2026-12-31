"""Match lattice three-point disks to the SWY tensor structures and extract the six couplings.
Units C_{D^2}=1 (powers of C restored by hand).  NO supersymmetry input anywhere."""
import itertools, sys, numpy as np
from lattice import *
def eps3(i,j,k): return (i-j)*(j-k)*(k-i)/2
def thooft():
    eta=np.zeros((3,4,4)); etb=np.zeros((3,4,4))
    for a in range(3):
        for m in range(3):
            for n in range(3): eta[a,m,n]=etb[a,m,n]=eps3(a+1,m+1,n+1)
        eta[a,3,a]=1; eta[a,a,3]=-1; etb[a,3,a]=-1; etb[a,a,3]=1
    return eta,etb
eta,etb=thooft()
Sig=np.concatenate([eta.astype(complex),1j*etb]); Sib=np.concatenate([-eta.astype(complex),1j*etb])
for a in range(6):
    for b in range(6): assert np.allclose(Sig[a]@Sib[b]+Sig[b]@Sib[a],2*(a==b)*np.eye(4))
tau=np.array([[[0,1],[1,0]],[[0,-1j],[1j,0]],[[1,0],[0,-1]]],complex)
sg=np.concatenate([[np.eye(2)],1j*tau]); sgb=np.concatenate([[np.eye(2)],-1j*tau])
COUP=['ll','tt','a','m','1','2']
def raise_dot(ad,s): return (2,1*s) if ad==1 else (1,-1*s)       # psi^{ad} = coef*psi_{other}
def lower_und(al,s): return (2,-1*s) if al==1 else (1,1*s)       # theta_al = coef*theta^{other}
def equations(alg,ybar=1,sd=1,su=1,gphase=0.,naive=False):
    """rows: dict(unknown->int), rhs phase (units of 2pi), check magnitude."""
    rows=[]
    def T(*V):
        r=alg.corr(*V)
        # naive: ignore the cyclicity-derived sign for the reversed (ND then DN) orientation
        if naive and r!=0:
            ys=[v[6] for v in V if v[6]!=0]
            if ys and ys[0]==-ybar: r=-r
        return r
    def eq(latt,ops,targ,c=None,mag=1.):
        # latt * prod phase(op) = c * targ
        if abs(latt)<1e-9 or abs(targ)<1e-9:
            assert abs(latt)<1e-9 and abs(targ)<1e-9,(ops,c,latt,targ); return
        assert abs(abs(latt)*mag/abs(targ)-1)<1e-9 or c is not None
        d={}
        for o in ops: d[o]=d.get(o,0)+1
        if c: d['c'+c]=d.get('c'+c,0)-1
        rows.append((d,((np.angle(targ)-np.angle(latt))/(2*np.pi))%1,None if c is None else (c,abs(latt)*mag/abs(targ))))
    # NS metrics:  positive kinetic terms for every boson.  Overall sign eta0 of <..>: fixed by one op pair
    e0=-1
    for i in range(5): eq(T(Vpsi(i,1),Vpsi(i,-1)),[Vpsi(i,1),Vpsi(i,-1)],e0)
    for ad in(1,2):          # wbar^{ad} w_ad
        o,cf=raise_dot(ad,sd); eq(T(Vw(o,ybar),Vw(ad,-ybar)),[Vw(o,ybar),Vw(ad,-ybar)],e0*cf)
    # NS leg helper: linear combination coefficient vector (v1,v2) on real pair -> component along op +-e_i
    # Phi contains f_+ V_{+} + f_- V_{-}, f_{+}=ph*X^{s}, X^s=(x1+ i s x2)/sqrt2
    def leg(i,v,sgnplus):  # returns (op, coefficient of X)
        z=[(v[0]-1j*t*v[1])/np.sqrt(2) for t in(1,-1)]   # v.x = z_+ X^+ + z_- X^-
        k=0 if abs(z[0])>1e-9 else 1; assert abs(z[1-k])<1e-9
        t=[1,-1][k]; return Vpsi(i,t*sgnplus),z[k]
    g=np.exp(2j*np.pi*gphase)
    nchi=2*np.sqrt(2); na=np.sqrt(2)     # xtilde^a=nchi chi^a, xtilde^mu=na a^mu (C=1)
    for A in range(1,5):
        for B in range(1,5):
            if A==B: continue
            i=[j for j in range(3) if abs(Sig[j,A-1,B-1])>.5][0]
            for ad in (1,2):   # -2 c_ll Sib^{AB} chi lam_{ad A} lam^{ad}_B
                o,cf=raise_dot(ad,sd)
                V,z=leg(i+2,(Sib[i,A-1,B-1],Sib[i+3,A-1,B-1]),1)
                # antisymmetrised tensor: both (ad,A),(o,B) orderings occur as separate ordered terms
                eq(g*T(V,Vlam(ad,A),Vlam(o,B)),[V,Vlam(ad,A),Vlam(o,B)],-2*z*cf,'ll',nchi)
            for al in (1,2):   # -2 c_tt Sig_AB chi th^{al A} th_al^B
                o,cf=lower_und(al,su)
                V,z=leg(i+2,(Sig[i,A-1,B-1],Sig[i+3,A-1,B-1]),1)
                eq(g*T(V,Vth(al,A),Vth(o,B)),[V,Vth(al,A),Vth(o,B)],-2*z*cf,'tt',nchi)
            V,z=leg(i+2,(Sig[i,A-1,B-1],Sig[i+3,A-1,B-1]),1)
            eq(g*T(V,Vmu(A,ybar),Vmu(B,-ybar)),[V,Vmu(A,ybar),Vmu(B,-ybar)],z,'m',nchi)
    for A in range(1,5):
        for ad in(1,2):
            o,cf=raise_dot(ad,sd)
            for al in(1,2):
                # -c_a sigma^mu_{al ad} a_mu (lam^{ad}_A th^{al A} + th lam)
                pair=(1,2) if al!=ad else (0,3); i=0 if al!=ad else 1
                V,z=leg(i,(sg[pair[0],al-1,ad-1],sg[pair[1],al-1,ad-1]),1 if i==0 else -1)
                eq(g*T(V,Vlam(o,A),Vth(al,A)),[V,Vlam(o,A),Vth(al,A)],-z*cf,'a',na)
                eq(g*T(V,Vth(al,A),Vlam(o,A)),[V,Vlam(o,A),Vth(al,A)],-z*cf,'a',na)
            eq(g*T(Vw(ad,-ybar),Vlam(o,A),Vmu(A,ybar)),[Vw(ad,-ybar),Vlam(o,A),Vmu(A,ybar)],-cf,'1')
            eq(g*T(Vw(ad,ybar),Vmu(A,-ybar),Vlam(o,A)),[Vw(ad,ybar),Vmu(A,-ybar),Vlam(o,A)],cf,'2')
    return rows
def solve(rows,extra=()):
    names=[]; 
    for d,_,_ in rows:
        for k in d:
            if k not in names: names.append(k)
    names=[n for n in names if not(isinstance(n,str))]+['c'+c for c in COUP]
    ix={n:i for i,n in enumerate(names)}
    A=np.zeros((len(rows),len(names)),dtype=object); b=[]
    for r,(d,p,_) in enumerate(rows):
        for k,v in d.items(): A[r,ix[k]]+=v
        b.append(p)
    A=[list(x) for x in A]; m=len(A); piv=[]; r=0
    for c in range(len(names)):
        while True:
            nz=[i for i in range(r,m) if A[i][c]!=0]
            if len(nz)<=1: break
            p=min(nz,key=lambda i:abs(A[i][c]))
            for i in nz:
                if i!=p:
                    q=A[i][c]//A[p][c]; A[i]=[x-q*y for x,y in zip(A[i],A[p])]; b[i]=(b[i]-q*b[p])
        nz=[i for i in range(r,m) if A[i][c]!=0]
        if nz:
            i=nz[0]; A[r],A[i]=A[i],A[r]; b[r],b[i]=b[i],b[r]; piv.append((r,c)); r+=1
    res=max([abs(b[i]-round(b[i])) for i in range(r,m)]+[0])
    return names,A,b,piv,res
def sols(names,A,b,piv,n=200,seed=0):
    rng=np.random.default_rng(seed); out=[]
    pc={c for _,c in piv}
    for t in range(n):
        u=rng.random(len(names)) if t else np.zeros(len(names))
        for r,c in reversed(piv):
            p=A[r][c]; s=b[r]-sum(A[r][j]*u[j] for j in range(c+1,len(names)))
            u[c]=(s+(rng.integers(abs(p)) if t else 0))/p
        out.append(dict(zip(names,u)))
    return out
def run(**kw):
    alg=Alg(kw.pop('seed',None)); rows=equations(alg,**kw)
    mags={}
    for _,_,c in rows:
        if c: mags.setdefault(c[0],set()).add(round(c[1],9))
    names,A,b,piv,res=solve(rows)
    S=sols(names,A,b,piv)
    ph=lambda x: np.exp(2j*np.pi*x)
    I1={complex(np.round(ph(s['cll']+s['ctt']-2*s['ca']),6)) for s in S}
    I2={complex(np.round(ph(s['cll']+s['cm']-s['c1']-s['c2']),6)) for s in S}
    return dict(n=len(rows),res=res,mags=mags,I1=I1,I2=I2,rank=len(piv),nun=len(names),sols=S,alg=alg)
if __name__=="__main__":
    for kw in [dict(),dict(ybar=-1),dict(seed=5),dict(seed=6,ybar=-1),dict(gphase=.25),dict(gphase=.137),dict(sd=-1),dict(su=-1),dict(sd=-1,su=-1),dict(naive=True)]:
        r=run(**kw)
        print(kw,"eqs",r['n'],"unknowns",r['nun'],"rank",r['rank'],"inconsistency %.1e"%r['res'],"|c|",{k:sorted(v) for k,v in r['mags'].items()},"phase I1",r['I1'],"phase I2",r['I2'])
