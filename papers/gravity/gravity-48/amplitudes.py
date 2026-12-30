"""Tree 2->2 amplitudes of two massive gravitons in Hassan-Rosen bimetric gravity, rebuilt from the action. Any helicities, complex s, batched.
S = Mg^2/2 sqrt(g)R(g) + Mf^2/2 sqrt(f)R(f) - (m0^2/ ...)sqrt(g) sum_n beta_n e_n(sqrt(g^-1 f)), flat vacuum g=f=eta. Units: graviton mass 1.
1/Mg^2+1/Mf^2 = 1 (this is the strength of massive exchange between unlike sources); x=1/Mg^2 in (0,1]. x=1 is dRGT (f frozen).
Massless coupling 1/Mpl^2 = 1/(Mg^2+Mf^2) = x(1-x).
Potential: beta1+2beta2+beta3=1, flat vacuum fixes beta0, beta4; free: b2,b3. All legs incoming; perturbations are kept as nilpotent bookkeeping.
Copied from explorations/go-for-gold/massive/bigamp.py. A second code, refb_amp.py in that folder, agrees with it."""
import numpy as np, itertools
eta=np.diag([1.,-1,-1,-1])
def mul(sub,A,B):
    """A,B: dict {subset: array(batch...,indices)}"""
    i,o=sub.split('->');a,b=i.split(',');s='...'+a+',...'+b+'->...'+o;out={}
    for p,x in A.items():
        for q,y in B.items():
            if p&q: continue
            v=np.einsum(s,x,y);out[p|q]=out[p|q]+v if p|q in out else v
    return out
def lin(*cs):
    out={}
    for c,A in cs:
        for p,x in A.items(): out[p]=out[p]+c*x if p in out else c*x
    return out
def smap(s,A): return {p:np.einsum(s,x) for p,x in A.items()}
def EH(H,K,n):
    """coefficient of sqrt(g) g^{mn}(GG-GG) (first-order form of sqrt(g)R up to total derivatives), H lower-index perturbation"""
    I={0:np.eye(4)};hud=smap('ab,...bc->...ac'.replace('ab,',''),H) if 0 else {p:np.einsum('ab,...bc->...ac',eta,x) for p,x in H.items()}
    P=I;inv=dict(I);sg=1;T=[];Q=I
    for r in range(n):
        P=mul('ab,bc->ac',P,hud);sg=-sg;inv=lin((1,inv),(sg,P));T.append(smap('...aa->...',P))
    Gi={p:np.einsum('...ab,bc->...ac',x,eta) for p,x in inv.items()}
    L=lin(*[((-1)**r*.5/(r+1),T[r]) for r in range(n)])
    one={0:np.ones(())};sq=one;term=one
    for r in range(1,n+1): term=mul(',->',term,L);term=lin((1/r,term));sq=lin((1,sq),(1,term))
    dH={p:1j*np.einsum('...a,...bc->...abc',K[p],x) for p,x in H.items()}
    Gl=lin(*[(.5,smap('...bac->...abc',dH)),(.5,smap('...cab->...abc',dH)),(-.5,dH)])
    Gu=mul('ad,dbc->abc',Gi,Gl);tr=smap('...bab->...a',Gu)
    LL=lin((1,mul('amb,bna->mn',Gu,Gu)),(-1,mul('amn,a->mn',Gu,tr)))
    LL=mul('mn,mn->',Gi,LL)
    return mul(',->',sq,LL),sq,inv
def esym(Y,n):
    """e_0..e_4 of matrix 1+Y? -> here of Y itself, by Newton identities"""
    T=[];Q={0:np.eye(4)}
    for r in range(4): Q=mul('ab,bc->ac',Q,Y);T.append(smap('...aa->...',Q))
    e=[{0:np.ones(())}]
    for k in range(1,5): e.append(lin(*[((-1)**(i-1)/k,mul(',->',e[k-i],T[i-1])) for i in range(1,k+1)]))
    return e
def lagr(hs,ls,ks,x,b2,b3):
    """multilinear coefficient. hs,ls: list of (batch,4,4) lower-index perturbations of g and f; ks lower momenta (batch,4)"""
    n=len(hs);full=(1<<n)-1;K={}
    for S in range(1,1<<n): K[S]=sum(ks[i] for i in range(n) if S>>i&1)
    H={1<<i:h for i,h in enumerate(hs)};F={1<<i:l for i,l in enumerate(ls)}
    Mg2=1/x;Lg,sq,ginv=EH(H,K,n);out=.5*Mg2*SGN*Lg[full]
    if x<1:
        Lf,_,_=EH(F,K,n);out=out+.5/(1-x)*SGN*Lf[full]
    # potential: g^-1 f = 1+X ; sqrt=1+Y ; sum beta_n e_n(1+Y)=sum_k a_k e_k(Y)
    fud=lin((1,{0:np.eye(4)}),(1,{p:np.einsum('ab,...bc->...ac',eta,y) for p,y in F.items()}))
    Gm=mul('ab,bc->ac',ginv,fud);X={p:y for p,y in Gm.items() if p}
    Y={};P={0:np.eye(4)}
    for r,c in zip(range(1,n+1),(.5,-1/8,1/16,-5/128)): P=mul('ab,bc->ac',P,X);Y=lin((1,Y),(c,P))
    # e_n(1+Y)=sum_k C(4-k,n-k) e_k(Y)
    b1=1-2*b2-b3;b0=-(3*b1+3*b2+b3);b4=-(b1+3*b2+3*b3);be=[b0,b1,b2,b3,b4]
    from math import comb
    e=esym(Y,n);V=lin(*[(sum(be[j]*comb(4-k,j-k) for j in range(k,5)),e[k]) for k in range(5)])
    V=mul(',->',sq,V)
    return out-MU*V[full]
SGN=1.;MU=1.
basis=[]
for a in range(4):
    for b in range(a,4):
        e=np.zeros((4,4));e[a,b]=e[b,a]=1 if a==b else 1/np.sqrt(2);basis.append(e)
B=np.array(basis);Z=np.zeros_like(B)
Bg=np.concatenate([B,Z]);Bf=np.concatenate([Z,B])   # 20 off-shell directions
_Q={}
def quadform(x):
    """Hessian = Q0 + k_a k_b Q2ab ; plus de Donder-type gauge fixing for the massless combination"""
    if x in _Q: return _Q[x]
    nb=20 if x<1 else 10
    G,Fm=Bg[:nb],Bf[:nb]
    def raw(k):
        k=np.broadcast_to(k,(nb,nb,4))
        return lagr([G[:,None]+0j,G[None]+0j],[Fm[:,None]+0j,Fm[None]+0j],[k,-k],x,0.,0.)*np.ones((nb,nb))
    I=np.eye(4);Q0=raw(0*I[0]);d=[raw(I[a])-Q0 for a in range(4)]
    Q2=np.array([[d[a] if a==b else (raw(I[a]+I[b])-Q0-d[a]-d[b])/2 for b in range(4)] for a in range(4)])
    if x<1:
        # massless field direction: h=l; gauge fix the combination Mg^2 h+Mf^2 l (all of its divergence)
        C=np.array([(1/x)*G[i]+(1/(1-x))*Fm[i] for i in range(nb)]);Cb=C-.5*np.einsum('iaa->i',C@eta)[:,None,None]*eta
        W=np.einsum('iab,bc->iac',Cb,eta)   # contract second index with k_c (lower) after raising
        gf=np.einsum('iac,jbd,ab->cdij',W,W,eta);Q2=Q2+XI*(gf+gf.transpose(1,0,2,3))/2
    _Q[x]=(Q0,Q2);return _Q[x]
XI=.37
def pol(E,p,ct,st,lam,conj=False):
    o=np.ones_like(E)+0j;z=0*o
    if lam==0: return np.stack([p*o,E*st,z,E*ct],-1)
    return np.stack([z,-lam*ct*o,(1j if conj else -1j)*o,lam*st*o],-1)/np.sqrt(2)
def pol2(*a,conj=False):
    *k,lam=a;e=lambda l:pol(*k,l,conj);o=lambda u,v:np.einsum('...a,...b->...ab',u,v)
    if abs(lam)==2: return o(e(lam//2),e(lam//2))
    if abs(lam)==1: return (o(e(lam),e(0))+o(e(0),e(lam)))/np.sqrt(2)
    return (o(e(1),e(-1))+o(e(-1),e(1))+2*o(e(0),e(0)))/np.sqrt(6)
low=lambda T:np.einsum('ab,...bc,cd->...ad',eta,T,eta)
def kin(s,t):
    s=np.asarray(s,complex);r=np.sqrt(s);rm=np.sqrt(s-4);E=r/2;p=rm/2;ct=1+2*t/(s-4);st=np.sqrt(-t+0j)*2/rm*np.sqrt(1+t/(s-4))
    z=0*E;ks=[np.stack(v,-1) for v in([E,z,z,p],[E,z,z,-p],[-E,-p*st,z,-p*ct],[-E,p*st,z,p*ct])]
    return E,p,ct,st,[k@eta for k in ks]
def amps(s,t,x,b2,b3,hel):
    """hel: list of (l1,l2,l3,l4), returns array (len(hel),len(s)) of M(12->34), massive external gravitons with unit norm."""
    E,p,ct,st,ks=kin(s,t);H=range(-2,3)
    e=[{l:low(pol2(E,p,1.,0.*E,l)) for l in H},{l:low(pol2(E,p,-1.,0.*E,l)) for l in H},{l:low(pol2(E,p,ct,st,l,conj=True)) for l in H},{l:low(pol2(E,p,-ct,-st,l,conj=True)) for l in H}]
    # massive mode: h = cg*phi, l = cf*phi with Mg^2 cg^2+Mf^2 cf^2 fixed and Mg^2 cg+Mf^2 cf=0 -> cg = x*N, cf=-(1-x)*N ; N^2(x+1-x)=1
    cg,cf=x*2,-(1-x)*2    # factor 2: canonical normalisation (Mpl^2/8 (dh)^2 -> 1/2 (dphi)^2)
    hs=[np.stack([e[i][h[i]] for h in hel]) for i in range(4)]       # (nh,ns,4,4)
    out=lagr([cg*y for y in hs],[cf*y for y in hs],ks,x,b2,b3)
    Q0,Q2=quadform(x);nb=len(Q0);G,Fm=Bg[:nb],Bf[:nb]
    for(i,j,k,l)in((0,1,2,3),(0,2,1,3),(0,3,1,2)):
        q=ks[i]+ks[j];cache=[]
        for(a,b,sg)in((i,j,-1),(k,l,1)):
            prs=sorted({(h[a],h[b]) for h in hel});ix={pr:n for n,pr in enumerate(prs)}
            A=np.stack([e[a][u] for u,v in prs])[:,:,None];Bb=np.stack([e[b][v] for u,v in prs])[:,:,None]
            J=lagr([cg*A,cg*Bb,G+0j],[cf*A,cf*Bb,Fm+0j],[ks[a][:,None],ks[b][:,None],(sg*q)[:,None]],x,b2,b3)
            cache.append(J[[ix[(h[a],h[b])] for h in hel]])
        Q=Q0+np.einsum('sa,sb,abij->sij',q,q,Q2);Qi=np.linalg.inv(Q)
        out=out-np.einsum('hsi,sij,hsj->hs',cache[0],Qi,cache[1])
    return out
def setup():
    """fix sign of EH and MU so that the massive mode has mass 1 and right-sign unit kinetic term"""
    global SGN,MU
    e=np.zeros(4,complex);e[1]=1/np.sqrt(2);e[2]=1j/np.sqrt(2);h=np.outer(e,e)
    f=lambda w,x:lagr([2*x*h,2*x*h.conj()],[-2*(1-x)*h,-2*(1-x)*h.conj()],[np.array([w,0,0,0.]),np.array([-w,0,0,0.])],x,.3,.2)
    SGN=1.;MU=0.;k=(f(1.,.4)-f(0.,.4)).real;SGN=np.sign(k);
    kin_=abs(k);MU=1.;m=-(f(0.,.4)).real;MU=kin_/m
    return SGN,kin_,MU,[ (f(1.3,x)/(1.69-1)).real for x in(1.,.7,.4,.1)]
setup()

ALL=list(itertools.product(range(-2,3),repeat=4))
def orbit(h):
    a,b,c,d=h;o=[(a,b,c,d),(c,d,a,b),(b,a,d,c),(d,c,b,a)];return o+[tuple(-v for v in k) for k in o]
REP=sorted({max(orbit(h)) for h in ALL})      # one of each class under parity, time reversal and exchange: 97 of them
def arcs(t,x,b2,b3,hel=REP,Ns=(2,3,4,5),R=80.,n=8):
    """a_N(t): contour integral of M/(s-2+t/2)^(N+1) over |s-2+t/2|=R, i.e. the coefficient of (s-2+t/2)^N at fixed t"""
    c=2-t/2;w=np.exp(2j*np.pi*(np.arange(n//2)+.5)/n)
    M=amps(c+R*w,t,x,b2,b3,hel);return np.stack([(M*w**-N).real.mean(-1)/R**N for N in Ns],-1)
