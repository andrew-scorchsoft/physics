# Independent search for Q8 R-symmetries of a lift, exact lattice part + phases + spin lifts, and level matching of the order-64 group.
from walls import *
s2=sp.sqrt(2)
def qmul(a,b):
    a0,a1,a2,a3=a;b0,b1,b2,b3=b
    return (a0*b0-a1*b1-a2*b2-a3*b3,a0*b1+a1*b0+a2*b3-a3*b2,a0*b2-a1*b3+a2*b0+a3*b1,a0*b3+a1*b2-a2*b1+a3*b0)
Z,O=F(0),F(1); q1,qi,qj,qk=[tuple(O if a==b else Z for a in range(4)) for b in range(4)]
conj=lambda q:(q[0],-q[1],-q[2],-q[3]); addq=lambda a,b,s=1:tuple(x+s*y for x,y in zip(a,b))
AMB=lambda M:Bf.dot(M).dot(vF(np.array(B.inv().tolist(),dtype=object)))
Li=AMB(np.array(Mi.tolist(),dtype=object))[2:6,2:6]; Lj=AMB(np.array(Mj.tolist(),dtype=object))[2:6,2:6]
Lk=Li.dot(Lj); e0=np.array([O,Z,Z,Z],dtype=object); E=np.array([e0,Li.dot(e0),Lj.dot(e0),Lk.dot(e0)],dtype=object).T   # frame 1,i,j,k
Einv=E.T; assert (E.dot(Einv)==np.eye(4,dtype=int)).all()
def lrmat(l,r,den):    # x -> l x r^{-1} / den  (l, r unnormalised pure quaternions or 1)
    M=np.array([[qmul(qmul(l,e),conj(r))[a] for e in (q1,qi,qj,qk)] for a in range(4)],dtype=object)*F(1,den); return E.dot(M).dot(Einv)
assert (lrmat(qi,q1,1)==Li).all() and (lrmat(qj,q1,1)==Lj).all()
ax=[X['i'],X['j'],X['k']]
Kfr=np.array(ax+I0,dtype=object).T; Wfull=np.zeros((10,10),dtype=object); Wfull[:]=Z
for a in range(4): Wfull[2+a,a]=O
Wfull[:,4:]=Kfr; Wi_=inv(Wfull); Binv=vF(np.array(B.inv().tolist(),dtype=object)); PL=Binv.dot(Wfull); PR=Wi_.dot(Bf)
LS=[('1',q1,1,(0,1,2)),('jk',addq(qj,qk),2,(0,2,1)),('ki',addq(qk,qi),2,(2,1,0)),('ij',addq(qi,qj),2,(1,0,2))]
RS1=[(n,q) for n,q in (('i',qi),('j',qj),('k',qk))]; RS2=[(a+s+b,addq(x,y,1 if s=='+' else -1)) for (a,x),(b,y) in ((RS1[0],RS1[1]),(RS1[1],RS1[2]),(RS1[2],RS1[0])) for s in '+-']
def refl(a):     # matrix on I0 coordinates of the reflection in ambient a; None if not integral
    w=np.array([a.dot(et).dot(v) for v in I0],dtype=object); c=GIi.dot(w); n=nrm(a)
    M=np.array([[F(int(x==y))-2*c[x]*w[y]/n for y in range(3)] for x in range(3)],dtype=object)
    return M if all(t.denominator==1 for t in M.flatten()) else None
def cands(h):    # all R with given action h on I. det on right must be +1
    dh=int(fr(sp.Matrix(h.tolist()).det())); out=[]
    for ln,l,den,perm in LS:
        for rn,r in (RS1 if ln=='1' else RS2):
            D=lrmat(l,r,den)
            for sg in itertools.product((1,-1),repeat=3):
                A=np.zeros((3,3),dtype=object); A[:]=Z
                for a in range(3): A[perm[a],a]=F(sg[a])
                par=(1 if ln=='1' else -1)*sg[0]*sg[1]*sg[2]*dh
                if par!=1: continue
                T=np.zeros((10,10),dtype=object); T[:]=Z; T[:4,:4]=D;T[4:7,4:7]=A;T[7:,7:]=h
                M=PL.dot(T).dot(PR)
                if all(t.denominator==1 for t in M.flatten()):
                    M=np.array([[int(t) for t in x] for x in M],dtype=object); assert (M.T.dot(Gf).dot(M)==Gf).all()
                    out.append(dict(ln=ln,rn=rn,l=l,r=r,den=den,sg=sg,perm=perm,M=M,h=h))
    return out
def group(ai,aj):
    gi=Lift(Mi,ai); gj=Lift(Mj,aj); G=[one]; 
    for g in G:
        for x in (gi,gj):
            y=x*g
            if not any(y.same(z) for z in G): G.append(y)
    assert len(G)==8; return G
def solve1(A,b):     # A x=b mod 1 ; returns x0, torsion generators, connected directions
    U,S,V=smith(np.array(A,dtype=object)); n=S.shape[1]; rhs=U.dot(np.array(b,dtype=object)); y=[F(0)]*n; tors=[]; con=[]
    for r in range(len(rhs)):
        d=int(S[r,r]) if r<min(S.shape) else 0
        if d==0:
            if F(rhs[r]).denominator!=1: return None
        else:
            y[r]=F(rhs[r])/d
            if abs(d)>1: tors.append((abs(d),V[:,r]*F(1,d)))
    for r in range(n):
        if r>=min(S.shape) or S[r,r]==0: con.append(V[:,r])
    return V.dot(np.array(y,dtype=object)),tors,con
def find(G,M):
    r=[g for g in G if (g.M==M).all()]; return r[0] if r else None
def pinv(M): return np.array([[int(t) for t in x] for x in inv(M)],dtype=object)
def relations(R1,R2,G,gens):
    """list of (function of phases)->difference vector; linear solve by finite differences"""
    M1,M2=R1['M'],R2['M']; tgt=[]
    for M in (M1,M2):
        for g in gens:
            h=find(G,M.dot(g.M).dot(pinv(M)))
            if h is None: return None
            tgt.append(h)
    a=find(G,M1.dot(M1).dot(pinv(M2.dot(M2)))); b=find(G,M1.dot(M2).dot(M1).dot(pinv(M2)))
    if a is None or b is None: return None
    def f(x):
        r=[Lift(M1,x[:10]),Lift(M2,x[10:])]; out=[]; n=0
        for R in r:
            for g in gens: out+=[p-q for p,q in zip((R*g).a,(tgt[n]*R).a)]; n+=1
        out+=[p-q for p,q in zip((r[0]*r[0]).a,(a*(r[1]*r[1])).a)]; out+=[p-q for p,q in zip((r[0]*r[1]*r[0]).a,(b*r[1]).a)]
        return [t%1 for t in out]
    return f,a,b,tgt
def phases(R1,R2,G,gens):
    q=relations(R1,R2,G,gens)
    if q is None: return None
    f=q[0]; z=[F(0)]*20; c0=f(z); Dn=1009; A=[]
    for k in range(20):
        e=list(z); e[k]=F(1,Dn); r=f(e); col=[]
        for x,y in zip(r,c0):
            t=((x-y)%1)*Dn; t=int(t); col.append(t if t<Dn//2 else t-Dn)
        A.append(col)
    sol=solve1(np.array(A,dtype=object).T,[-c for c in c0])
    return None if sol is None else (sol,q)
# ---- spin part: right SO(5) on (x,y,z,u1,u2), u's an orthonormal frame of the right-moving part of I
sx=np.array([[0,1],[1,0]],complex); sy=np.array([[0,-1j],[1j,0]]); sz=np.diag([1,-1]).astype(complex); i2=np.eye(2)
g5=[1j*np.kron(a,b) for a,b in ((sx,sx),(sx,sy),(sx,sz),(sy,i2),(sz,i2))]
def spinlift(Rm):   # 4x4 spin matrix (up to sign) covering Rm in SO(5): solve S g_b = sum_a R_ab g_a S
    rows=[]
    for b in range(5):
        Q=sum(Rm[a,b]*g5[a] for a in range(5)); rows.append(np.kron(np.eye(4),g5[b].T)-np.kron(Q,np.eye(4)))
    U,S,V=np.linalg.svd(np.vstack(rows)); assert S[-1]<1e-9<1e-6<S[-2]; A=V[-1].conj().reshape(4,4); A=A/(np.linalg.det(A)**.25); 
    # normalise to Sp(2): real trace structure  S^{-1} = S^dagger and S = J S* J^-1
    A=A/np.sqrt(np.abs(np.trace(A@A.conj().T)/4)); J=Jm()
    for ph in (1,1j,np.exp(1j*pi/4),np.exp(-1j*pi/4)):
        T=A*ph
        if np.allclose(T,J@T.conj()@np.linalg.inv(J)): return T
    raise ValueError
_J=None
def Jm():
    global _J
    if _J is None:   # J g*_a = g_a J
        rows=[np.kron(np.eye(4),g5[a].conj().T)+np.kron(g5[a],np.eye(4)) for a in range(5)]
        U,S,V=np.linalg.svd(np.vstack(rows)); assert S[-1]<1e-9; _J=V[-1].conj().reshape(4,4)
    return _J
def rframe(f):    # orthonormal frame of right-moving part of I (perp to f in I), f ambient
    g=[v for v in perp2(f)] if nrm(f)>0 else None
    a=g[0]; b=g[1]-a*(g[1].dot(et).dot(a)/nrm(a)); fl_=lambda v:np.array([float(t) for t in v])
    return [fl_(a)/math.sqrt(-nrm(a)),fl_(b)/math.sqrt(-nrm(b))]
class El:
    def __init__(s,e,l,r,S): s.e=e;s.l=np.array(l,float);s.r=np.array(r,float);s.S=S
    def __mul__(a,b): return El(a.e*b.e,qmul(a.l,b.l),qmul(a.r,b.r),a.S@b.S)
    def key(s): return (str(s.e.M.tolist()),tuple(str(x) for x in s.e.a),tuple(np.round(s.l,4)+0.),tuple(np.round(s.r,4)+0.),tuple((np.round(s.S,3)+0.).flatten()))
def full_el(M,a,l,r,fr5):
    A=AMB(M).astype(float); Rm=np.array([[-fr5[p].dot(et.astype(float)).dot(A).dot(fr5[q]) for q in range(5)] for p in range(5)]); assert np.allclose(Rm.T@Rm,np.eye(5))
    return El(Lift(M,a),l,r,spinlift(Rm))
def gen_group(gs,cap=600):
    I_=El(one,(1,0,0,0),(1,0,0,0),np.eye(4,dtype=complex)); el=[I_]; keys={I_.key()}
    for x in el:
        for g in gs:
            y=g*x; k=y.key()
            if k not in keys: keys.add(k); el.append(y)
            if len(el)>cap: return el
    return el
def fermions_quat(gi,gj):   # fix signs of S_i,S_j irrelevant (Q8 either way); squares must be -1 with l^2=-1
    assert np.allclose(gi.S@gi.S,-np.eye(4)) and np.allclose(gj.S@gj.S,-np.eye(4))
lim=lambda x:F(x).limit_denominator(48)
def level(y,I_):
    n=1; x=y
    while x.key()!=I_.key(): x=x*y; n+=1
    ang=lambda c:lim(math.acos(max(-1,min(1,c)))/(2*pi))
    p,q=ang(y.l[0]),ang(y.r[0]); uL=(p+q,q-p)
    Rm=np.array([[(-np.trace(g5[a]@y.S@g5[b]@np.linalg.inv(y.S))/4).real for b in range(5)] for a in range(5)])
    w=np.linalg.eigvals(Rm); an=sorted(lim(abs(np.angle(t))/(2*pi)) for t in w); assert an[0]==0 and an[1]==an[2] and an[3]==an[4],an
    a,b=an[1],an[3]
    if abs(np.trace(y.S).real-4*math.cos(pi*a)*math.cos(pi*b))>1e-6: b=b+1
    assert abs(np.trace(y.S).real-4*math.cos(pi*a)*math.cos(pi*b))<1e-6
    def dl(u):
        assert all((n*t).denominator==1 for t in u) and (n*(u[0]+u[1]))%2==0,(n,u)
        th=[t%1 for t in u]; return F(n)*(sum(t*(1-t) for t in th)+sum(t*t for t in u))/2
    base=dl(uL)-dl((a,b))
    V,Gk,Gi=kdata(y.e); r=V.shape[1]; out=set()
    ch=np.array([y.e.s(V[:,t]) for t in range(r)],dtype=object); v=Gi.dot(ch)
    rng=range(n) if r<=2 else range(2)
    # n p^2/2 mod 1 for p in K*+v : value at v, differences linear + quadratic; check on 0, e_a, e_a+e_b is enough when all vanish
    pts=[np.zeros(r,dtype=int).astype(object)]
    for t in range(r):
        e=pts[0].copy(); e[t]=1; pts.append(e); pts.append(-e)
        for t2 in range(t):
            e2=e.copy(); e2[t2]=1; pts.append(e2)
    for m_ in pts:
        c=v+Gi.dot(m_); out.add((n*c.dot(Gk).dot(c)/2+base)%1)
    return n,out
