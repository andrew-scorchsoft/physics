"""Tree-level 2->2 amplitudes of dRGT massive gravity (m=1, kappa=1), any helicity, complex s.
Action from Bellazzini et al. 2304.02550 App. A. All legs incoming; h = sum_i eps_i e^{ik_i x} with
nilpotent bookkeeping (component S = subset of legs). Gives A_{l1 l2}(t) = eq. (12) of that paper."""
import numpy as np, itertools
eta=np.diag([1.,-1,-1,-1]).astype(complex)   # mostly minus
N=16
PAIRS=[(a,b,a|b) for a in range(N) for b in range(N) if a&b==0]
def mul(sub,A,B):
    """product of two algebra-valued tensors with einsum rule sub"""
    out=None
    nzA=[a for a in range(N) if np.any(A[a])]; nzB=[b for b in range(N) if np.any(B[b])]
    for a in nzA:
        for b in nzB:
            if a&b: continue
            v=np.einsum(sub,A[a],B[b])
            if out is None: out=np.zeros((N,)+np.shape(v),complex)
            out[a|b]+=v
    if out is None:
        v=np.einsum(sub,A[0],B[0]); out=np.zeros((N,)+np.shape(v),complex)
    return out
def action(hs,ks,c3,d5,tern=True):
    """multilinear coefficient of S/V (kappa: M_pl=2 so quadratic part is canonical-ish), legs hs (lower idx), ks lower idx"""
    global N
    n=len(hs); full=(1<<n)-1; N=1<<n
    H=np.zeros((N,4,4),complex)
    for i,h in enumerate(hs): H[1<<i]=h
    K=np.zeros((N,4),complex)
    for S in range(1<<n):
        for i in range(n):
            if S>>i&1: K[S]+=ks[i]
    one=np.zeros((N,),complex); one[0]=1
    hud=np.einsum('ab,sbc->sac',eta,H)           # h^a_c with eta
    # inverse metric: eta - h + hh - ...
    P=np.zeros((N,4,4),complex);P[0]=np.eye(4); inv=P.copy(); sgn=1
    for r in range(4):
        P=mul('ab,bc->ac',P,hud); sgn=-sgn; inv=inv+sgn*P
    Ginv=np.einsum('sab,bc->sac',inv,eta)
    # sqrt(-g)=exp(1/2 tr ln(1+h))
    T=[];Q=np.zeros((N,4,4),complex);Q[0]=np.eye(4)
    for r in range(4):
        Q=mul('ab,bc->ac',Q,hud); T.append(np.einsum('saa->s',Q))
    L=0.5*(T[0]-T[1]/2+T[2]/3-T[3]/4)
    sq=one.copy();term=one.copy()
    for r in range(1,5):
        term=mul(',->',term,L)/r; sq=sq+term
    # Christoffel (lower): G_{a,bc}=1/2(d_b h_ac + d_c h_ab - d_a h_bc), d->iK
    dH=1j*np.einsum('sa,sbc->sabc',K,H)
    Gl=0.5*(np.einsum('sbac->sabc',dH)+np.einsum('scab->sabc',dH)-dH)
    Gu=mul('ad,dbc->abc',Ginv,Gl)
    G2=mul('amb,bna->mn',Gu,Gu)
    tr=np.einsum('sbab->sa',Gu)
    G3=mul('amn,a->mn',Gu,tr)
    LL=mul('mn,mn->',Ginv,G2-G3)
    LEH=mul(',->',sq,LL)
    # sign: mostly-minus metric; fixed below by matching sign to Fierz-Pauli
    hm=mul('ab,bc->ac',Ginv,H)
    W=[];Q=np.zeros((N,4,4),complex);Q[0]=np.eye(4)
    for r in range(4):
        Q=mul('ab,bc->ac',Q,hm); W.append(np.einsum('saa->s',Q))
    h1,h2,h3,h4=W
    m=lambda a,b:mul(',->',a,b)
    c1=2*c3+.5;c2=-3*c3-.5;d1=-6*d5+1.5*c3+5/16;d2=8*d5-1.5*c3-.25;d3=3*d5-.75*c3-1/16;d4=-6*d5+.75*c3
    h11=m(h1,h1)
    V=h2-h11 + c1*h3+c2*m(h2,h1)+c3*m(h11,h1) + d1*h4+d2*m(h3,h1)+d3*m(h2,h2)+d4*m(h2,h11)+d5*m(h11,h11)
    Lm=m(sq,V)
    # S = Mpl^2/2 [ R - (1/4) V ]  -> with R~ LL (up to sign), Mpl^2=1
    return (SGN*0.5*LEH-0.125*Lm)[full]
SGN=1.0
basis=[]
for a in range(4):
    for b in range(a,4):
        e=np.zeros((4,4),complex);e[a,b]=e[b,a]=1 if a==b else 1/np.sqrt(2);basis.append(e)
B=np.array(basis)
_Q={}
def _raw(k): return np.array([[action([x,y],[k,-k],0,0) for y in B] for x in B])
def quad(k):
    """Hessian S2(k) = Q0 + k_a k_b Qab, cached (exact, since S2 is quadratic in k)"""
    if SGN not in _Q:
        I=np.eye(4);Q0=_raw(0*I[0]);d=[_raw(I[a])-Q0 for a in range(4)]
        _Q[SGN]=(Q0,np.array([[d[a] if a==b else (_raw(I[a]+I[b])-Q0-d[a]-d[b])/2 for b in range(4)] for a in range(4)]))
    Q0,Q2=_Q[SGN]; return Q0+np.einsum('a,b,abij->ij',k,k,Q2)
def fields(k):  return k
def pol(E,p,ct,st,lam):
    """spin-1 pol (upper), incoming, momentum p along (st,0,ct)"""
    if lam==0: return np.array([p,E*st,0,E*ct],complex)
    return np.array([0,-lam*ct,-1j,lam*st],complex)/np.sqrt(2)
def pol2(E,p,ct,st,lam):
    e=lambda l:pol(E,p,ct,st,l); o=np.outer
    if abs(lam)==2: return o(e(lam//2),e(lam//2))
    if abs(lam)==1: return (o(e(lam),e(0))+o(e(0),e(lam)))/np.sqrt(2)
    return (o(e(1),e(-1))+o(e(-1),e(1))+2*o(e(0),e(0)))/np.sqrt(6)
# (e(-1) conj relation: e(l)* = -e(-l) up to convention; handled by conj below through explicit formula)
def polconj(E,p,ct,st,lam):
    """formal conjugate: st,ct,E,p treated as real"""
    flip=np.conj
    def e(l):
        if l==0: return np.array([p,E*st,0,E*ct],complex)
        return np.array([0,-l*ct,+1j,l*st],complex)/np.sqrt(2)
    o=np.outer
    if abs(lam)==2: return o(e(lam//2),e(lam//2))
    if abs(lam)==1: return (o(e(lam),e(0))+o(e(0),e(lam)))/np.sqrt(2)
    return (o(e(1),e(-1))+o(e(-1),e(1))+2*o(e(0),e(0)))/np.sqrt(6)
low=lambda T: eta@T@eta
def amp(s,t,l1,l2,c3,d5):
    """elastic helicity amplitude M^{l1 l2}_{l1 l2}(s,t), m=1; normalised so Mpl=1"""
    s=complex(s);E=np.sqrt(s)/2;p=np.sqrt(s-4)/2;ct=1+2*t/(s-4);st=np.sqrt(1-ct*ct+0j)
    k1=np.array([E,0,0,p]);k2=np.array([E,0,0,-p]);k3=np.array([E,p*st,0,p*ct]);k4=np.array([E,-p*st,0,-p*ct])
    e1=pol2(E,p,1,0,l1);e2=pol2(E,p,-1,0,l2)
    e3=polconj(E,p,ct,st,l1);e4=polconj(E,p,-ct,-st,l2)
    hs=[low(x) for x in(e1,e2,e3,e4)];ks=[eta@k for k in(k1,k2,-k3,-k4)]
    # canonical normalisation: S2 residue fixed numerically (see norm())
    M=action(hs,ks,c3,d5)
    for (i,j,k,l) in((0,1,2,3),(0,2,1,3),(0,3,1,2)):
        q=ks[i]+ks[j]
        J1=np.array([action([hs[i],hs[j],b],[ks[i],ks[j],-q],c3,d5) for b in B])
        J2=np.array([action([hs[k],hs[l],b],[ks[k],ks[l],q],c3,d5) for b in B])
        M+=-J1@np.linalg.solve(quad(q),J2)
    return M*NRM**4
NRM=1.0
def norm():
    """fix sign of EH and normalisation from the 2-pt function on-shell"""
    global SGN,NRM
    res=[]
    for SGN_ in(1.,-1.):
        SGN=SGN_
        # propagator in polarisation direction ++ at rest: S2 = Z (w^2-1)
        e=np.zeros(4,complex);e[1]=1/np.sqrt(2);e[2]=1j/np.sqrt(2);h=np.outer(e,e)
        f=lambda w:action([h,h.conj()],[np.array([w,0,0,0]),np.array([-w,0,0,0])],0,0)
        z0,z2=f(0.),f(1.3); res.append((SGN,z0,(z2-z0)/1.69))
    return res
if __name__=="__main__":
    print(norm())
