"""Independent check of the order-g_B sum (CHECK-ORDER-G.md). Run: python -B check_check_order_g.py (numpy, scipy; under a minute)
Written from scratch in chiral D(-1) superspace: Q+ = d/dTheta, Q- = Theta Gamma d_X. Rows (a)-(e) and checks of (b), (e), [A], [B]
were run before ORDER-G-SUM.md was opened; the kappa^4 control at the end was added afterwards, with the same independent code."""
import numpy as np, itertools
from scipy.linalg import expm
rng=np.random.default_rng(5)
# ---------- 10d chiral gammas, 16=(alpha,A)+(alphadot,A) ----------
s=[np.array([[0,1],[1,0]],complex),np.array([[0,-1j],[1j,0]]),np.array([[1,0],[0,-1]],complex)]
I2=np.eye(2); sig=[np.eye(2,dtype=complex)]+[1j*x for x in s]; sigb=[np.eye(2,dtype=complex)]+[-1j*x for x in s]
eps=np.array([[0,1],[-1,0]],complex)
def asym(i,j,v=1):
    m=np.zeros((4,4),complex); m[i,j]=v; m[j,i]=-v; return m
S=[]
for (i,j,k,l,sg) in [(0,1,2,3,1),(0,2,3,1,1),(0,3,1,2,1)]:
    S.append(asym(i,j)+asym(k,l)); S.append(1j*(asym(i,j)-asym(k,l)))
eps4=np.zeros((4,)*4)
for p in itertools.permutations(range(4)):
    eps4[p]=np.linalg.det(np.eye(4)[list(p)])
G=[]; 
def build(c1,c2):
    G=[]
    for m in range(4):
        g=np.zeros((16,16),complex); b=np.kron(sig[m],np.eye(4)); g[:8,8:]=b; g[8:,:8]=b.T; G.append(g)
    for a in range(6):
        g=np.zeros((16,16),complex)
        g[:8,:8]=c1*np.kron(eps,S[a]); g[8:,8:]=c2*np.kron(eps,0.5*np.einsum('ijkl,kl->ij',eps4,S[a])); G.append(g)
    return G
def tilde(G): return [np.linalg.inv(g) for g in G]
best=None
for c2 in (1,-1,1j,-1j):
    G=build(1,c2); Gt=tilde(G)
    e=max(abs(G[m]@Gt[n]+G[n]@Gt[m]-2*(m==n)*np.eye(16)).max() for m in range(10) for n in range(10))
    if best is None or e<best[0]: best=(e,c2)
G=build(1,best[1]); Gt=tilde(G)
assert best[0]<1e-12, best
GG=np.zeros((10,10,16,16),complex)
for m in range(10):
    for n in range(10):
        GG[m,n]=(Gt[m]@G[n]-Gt[n]@G[m])/2
# spin generator: X^M=a G^M b ; dX=w X  <-> da=c w_MN GG_MN a
w=rng.normal(size=(10,10)); w=w-w.T
D=np.einsum('mn,mnij->ij',w,GG)
lhs=np.array([sum(w[m,n]*G[n] for n in range(10)) for m in range(10)]).ravel()
rhs=np.array([D.T@G[m]+G[m]@D for m in range(10)]).ravel()
cspin=(lhs@rhs.conj())/(rhs@rhs.conj()); assert abs(lhs-cspin*rhs).max()<1e-10
# ---------- Grassmann algebra ----------
class Gr:
    """dict mask->coef"""
    __slots__=('d',)
    def __init__(s,d=None): s.d=d or {}
    def __add__(s,o):
        if not isinstance(o,Gr): o=Gr({0:o})
        d=dict(s.d)
        for k,v in o.d.items(): d[k]=d.get(k,0)+v
        return Gr(d)
    __radd__=__add__
    def __mul__(s,o):
        if not isinstance(o,Gr): return Gr({k:v*o for k,v in s.d.items()})
        d={}
        for a,x in s.d.items():
            for b,y in o.d.items():
                if a&b: continue
                t=a>>1; n=0
                while t: n+=bin(t&b).count('1'); t>>=1
                d[a|b]=d.get(a|b,0)+(-x*y if n&1 else x*y)
        return Gr(d)
    def __rmul__(s,o): return s*o
    def __neg__(s): return s*(-1)
    def __sub__(s,o): return s+(-o if isinstance(o,Gr) else -o)
    def clean(s,t=1e-13): return Gr({k:v for k,v in s.d.items() if abs(v)>t})
    def coef(s,m): return s.d.get(m,0)
    def mx(s): return max([abs(v) for v in s.d.values()],default=0)
def gen(i): return Gr({1<<i:1.0+0j})
def lin(M,v):  # matrix times grassmann vector
    out=[]
    for r in M:
        t=Gr()
        for c,x in zip(r,v):
            if abs(c)>1e-14: t=t+x*c
        out.append(t)
    return out
def bil(a,M,b):
    t=Gr()
    mb=lin(M,b)
    for x,y in zip(a,mb):
        if x.d and y.d: t=t+x*y
    return t.clean()
Z=Gr()
c=cspin
def sp(): return rng.normal(size=2)+1j*rng.normal(size=2)
def vec(l,lt): # k_mu with k_mu sig^mu ~ l lt  (bispinor upper/lower chosen by contraction with G^mu)
    K=np.outer(l,lt); return np.array([np.trace(np.linalg.inv(sig[m])@K)/2 for m in range(4)])
# basis of 2-forms acting on undotted / dotted
def act(F4,chir):
    D=np.einsum('mn,mnij->ij',F4,GG[:4,:4]); return D[:8,:8] if chir==0 else D[8:,8:]
pairs=[(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)]
def sd_from(l):
    # want action on undotted index ~ l^a (l eps)_b ; zero on dotted
    T=np.kron(np.outer(eps@l,l),np.eye(4))   # maps theta -> (eps l)(l.theta)
    A=[];
    for (m,n) in pairs:
        F=np.zeros((4,4));F[m,n]=1;F[n,m]=-1
        A.append(np.concatenate([act(F,0).ravel(),act(F,1).ravel()]))
    A=np.array(A).T; b=np.concatenate([T.ravel(),np.zeros(64)])
    x,r,_,_=np.linalg.lstsq(A,b,rcond=None); assert abs(A@x-b).max()<1e-10
    F=np.zeros((4,4),complex)
    for v,(m,n) in zip(x,pairs): F[m,n]=v;F[n,m]=-v
    return F
cp=-c
def psi_of(F,th): # th : 16 list undotted
    M=cp*np.einsum('mn,mnij->ij',F,GG[:4,:4]); return [x.clean() for x in lin(M,th)]
def phi_of(psi,th): return [bil(th,G[4+a],psi)*0.5 for a in range(6)]
def lam_of(phi,k,th):
    # Lt=(1/3) * c w GG th , w_{a mu}=i k_mu phi_a = -w_{mu a}
    out=[Gr() for _ in range(16)]
    for a in range(6):
        M=sum(2*c*1j*k[m]*GG[4+a,m] for m in range(4))
        v=lin(M,th)
        for i in range(16):
            if v[i].d: out[i]=out[i]+phi[a]*v[i]*(1/3)
    return [x.clean() for x in out]
def Fm_of(L,k,th):
    A=[bil(th,G[m],L)*0.25 for m in range(4)]
    return [[(A[n]*(1j*k[m])-A[m]*(1j*k[n])).clean() for n in range(4)] for m in range(4)]
def dotv(p,v):
    t=Gr()
    for a,b in zip(p,v): t=t+b*a
    return t.clean()
def G3(L,M,N):
    if len({L,M,N})<3: return None
    return G[L]@Gt[M]@G[N]
def dirac(k): return sum(k[m]*G[m] for m in range(4))
# --- closure on Lambda-tilde : gens: th 0-7, ep 8-15, chi 16
def closure():
    l,lt=sp(),sp(); k=vec(l,lt); f=sp4()
    chi=gen(16)
    # on-shell dotted spinor: kernel of k-slash
    U,S_,Vh=np.linalg.svd(dirac(k)[:8,8:]); ker=Vh[4:].conj(); v=f@ker
    L=[Gr()]*8+[chi*x for x in v]
    th=[gen(i) for i in range(8)]+[Gr()]*8; ep=[Gr()]*8+[gen(8+i) for i in range(8)]
    dphi=[bil(L,G[4+a],ep) for a in range(6)]
    T1=[x*3 for x in lam_of(dphi,k,th)]          # rate = 3*lam_of
    A=[bil(th,G[m],L) for m in range(4)]
    F=[[A[n]*(1j*k[m])-A[m]*(1j*k[n]) for n in range(4)] for m in range(4)]
    T2=[Gr() for _ in range(16)]
    for m in range(4):
        for n in range(4):
            if m!=n:
                w_=lin(GG[m,n],ep)
                for i in range(8,16): T2[i]=T2[i]+F[m][n]*w_[i]
    tr=sum((bil(th,G[m],ep)*(1j*k[m]) for m in range(4)),Gr())
    T3=[tr*x if x.d else Gr() for x in L]
    keys=sorted({(i,m) for T in (T1,T2,T3) for i in range(16) for m in T[i].d})
    g=lambda T:np.array([T[i].coef(m) for i,m in keys])
    A_=np.array([-g(T2),-g(T3)]).T; sol=np.linalg.lstsq(A_,-g(T1),rcond=None)[0]
    print('closure: s_eps coefficient',sol[0],' translation sign',sol[1],' resid',abs(A_@sol+g(T1)).max(),' (c=%s)'%c.real)
    return sol[0]
def sp4(): return rng.normal(size=4)+1j*rng.normal(size=4)
se=closure()
# --- x from one-leg Ward identity: F.K(za,ep)= i p_par . (se F GG ep) G za
def fitx():
    l,lt=sp(),sp(); k=vec(l,lt); F=sdm_from(lt); assert abs(k@F).max()<1e-9
    pt=rng.normal(size=6)+1j*rng.normal(size=6)
    zd=[Gr()]*8+[gen(i) for i in range(8)]; ep=[Gr()]*8+[gen(8+i) for i in range(8)]
    dL=lin(se*np.einsum('mn,mnij->ij',F,GG[:4,:4]),ep)
    lhs=sum((bil(dL,G[4+a],zd)*(1j*pt[a]) for a in range(6)),Gr())
    rhs=Gr()
    for m in range(4):
        for n in range(4):
            if m!=n:
                for a in range(6): rhs=rhs+bil(zd,G3(4+a,m,n),ep)*(2*pt[a]*F[m,n])
    keys=sorted(set(lhs.d)|set(rhs.d)); a=np.array([lhs.coef(q) for q in keys]); b=np.array([rhs.coef(q) for q in keys])
    x=(b.conj()@a)/(b.conj()@b); print('x =',x,' resid',abs(a-x*b).max(),'size',abs(a).max()); return x
def sdm_from(lt):
    T=np.kron(np.outer(eps@lt,lt),np.eye(4)); A=[]
    for (m,n) in pairs:
        F=np.zeros((4,4));F[m,n]=1;F[n,m]=-1
        A.append(np.concatenate([act(F,1).ravel(),act(F,0).ravel()]))
    A=np.array(A).T; b=np.concatenate([T.ravel(),np.zeros(64)]); v=np.linalg.lstsq(A,b,rcond=None)[0]; assert abs(A@v-b).max()<1e-9
    F=np.zeros((4,4),complex)
    for q,(m,n) in zip(v,pairs): F[m,n]=q;F[n,m]=-q
    return F
x=fitx()
def run():
    l1,l2,t1,t2,eta=sp(),sp(),sp(),sp(),sp()
    k1,k2=vec(l1,t1),vec(l2,t2); pp=-(k1+k2)
    v=rng.normal(size=6)+1j*rng.normal(size=6); u=rng.normal(size=6)+1j*rng.normal(size=6)
    # p_perp^2 = -p_par^2
    tgt=-(pp@pp); aa,bb,cc=u@u,2*u@v,v@v-tgt; r=(-bb+np.sqrt(bb*bb-4*aa*cc))/(2*aa); pt=v+r*u
    assert abs(pt@pt+pp@pp)<1e-9
    th=[gen(i) for i in range(8)]+[Gr()]*8; top=255
    psf=psi_of(sd_from(eta),th); d=phi_of(psf,th)
    H=[]
    for l,k in((l1,k1),(l2,k2)):
        ps=psi_of(sd_from(l),th); ph=phi_of(ps,th); L=lam_of(ph,k,th); F=Fm_of(L,k,th)
        assert max(y.mx() for y in lin(dirac(k),ps))<1e-9 and max(y.mx() for y in lin(dirac(k),L))<1e-9
        H.append((ph,L,F,k))
    D=dotv(pt,d); P1,P2=dotv(pt,H[0][0]),dotv(pt,H[1][0])
    lamz=[sum((bil(h[1],G[m],psf)*pp[m] for m in range(4)),Gr()) for h in H]
    R={}
    R['a']=(P1*P2*D*D*0.5).coef(top)
    dot=sum((a*b for a,b in zip(H[0][0],H[1][0])),Gr())
    R['b']=(dot*(k1@k2)*(D*D*(-0.5))).coef(top)       # factor 1-M1.M2, M=i k phi
    R['b_boson_only']=-R['b']
    R['c']=((P1*lamz[1]+P2*lamz[0])*D*(1j)**3).coef(top)
    R['d']=(lamz[0]*lamz[1]*(1j)**2).coef(top)
    # e: F1_mn * 2 d_m phi2^a B_{a n} + (1<->2);  B_{an}= x p^L psf G_{L a n} psf
    E=Gr()
    p10=np.concatenate([pp,pt])
    B={}
    for a in range(6):
        for n in range(4):
            M=sum(p10[L]*G3(L,4+a,n) for L in range(10) if L not in(4+a,n)); B[a,n]=bil(psf,M,psf)*x
    for (i,j) in((0,1),(1,0)):
        for m in range(4):
            for n in range(4):
                if m==n: continue
                for a in range(6):
                    E=E+H[i][2][m][n]*H[j][0][a]*B[a,n]*(2*1j*H[j][3][m])
    R['e']=E.coef(top)
    ang=lambda a,b:a[0]*b[1]-a[1]*b[0]
    unit=(k1@k2)**2*ang(l1,eta)**2*ang(l2,eta)**2
    return {q:v/unit for q,v in R.items()}

print('--- rows, normalised to (a)=1')
for _ in range(3):
    R=run(); s_=R['a']; val={q:v/s_ for q,v in R.items()}; tot=sum(val[q] for q in 'abcde')
    print({q:round(v.real,6) for q,v in val.items()},' sum %.1e'%abs(tot))
    assert np.allclose([val[q] for q in 'abcde'],[1,3,-4,6,-6],atol=1e-6) and abs(tot)<1e-6
# --- size of x without a Ward identity: unitarity + IIB kinetic terms give |calB|=(1/4)|p z G z|, B-term = calB/2
#     gamma_ij completeness on the 8 on-shell components: sum_{i<j} g_ij^{ab} g_ij^{cd} = K (da dc - ..), K=28*8/56
K=28*8/56; Xn=np.sqrt(.5/(2*K)); assert abs(Xn/2-abs(x))<1e-12; print('|x| from supergravity norms',Xn/2,' from Ward identity',abs(x))
# --- W coupling: SWY (3.7)+(A.35) against pi y f_-^2 (D(-1)-D3 binding angle), alpha'=1
gs=16*np.pi**2.5; Cd=2**-1.5*np.pi**-.75*gs**.5; a_=(2*np.pi)**-3
print('W coupling: SWY',Cd**2/(2*a_),' binding angle',8*np.pi**4); assert np.isclose(Cd**2/(2*a_),8*np.pi**4)
# (b) measure: fermions + bosons for tilt
M=rng.normal(size=(6,4)); 
def meas(e):
    w=np.zeros((10,10)); w[4:,:4]=e*M; w[:4,4:]=-e*M.T
    V=expm(w); R=expm(np.einsum('mn,mnij->ij',c*w,GG))   # V: tangent rotated; actual slope = V21 V11^-1
    m=V[4:,:4]@np.linalg.inv(V[:4,:4])
    C,Sx,Sp,Cp=R[:8,:8],R[:8,8:],R[8:,:8],R[8:,8:]
    return m,np.sqrt(np.linalg.det(np.eye(6)+m@m.T)),1/np.linalg.det(Cp-Sp@np.linalg.inv(C)@Sx)
m,b,f=meas(1e-3); t=np.sum(m*m); print('boson',(b-1)/t,'fermion',((f-1)/t).real,'total',((b*f-1)/t).real)
# [A] photon exchange on shell: F1.[q^(q.N)]/q^2, N self-dual, q=k1+delta
l,lt=sp(),sp();k=vec(l,lt);F1=sdm_from(lt);N=sd_from(sp())+sd_from(sp()); Nm=sdm_from(sp())
for e in(1e-2,1e-4):
    o=[]
    for _ in range(3):
        q=k+e*(rng.normal(size=4)+1j*rng.normal(size=4))
        f=lambda N:(lambda J:np.sum(F1*(np.outer(q,J)-np.outer(J,q)))/(q@q))(q@N)
        o.append((abs(f(N)),f(Nm)/np.sum(F1*Nm)))
    print('A: eps',e,o)
# [B] scalar exchange on the D3: phi* sourced by (hard1,hard2,flux), bulk leg takes p.phi* and p.d
l1,l2,t1,t2_,eta=sp(),sp(),sp(),sp(),sp(); k=[vec(l1,t1),vec(l2,t2_)]; q=k[0]+k[1]; pp=-q
v=rng.normal(size=6)+1j*rng.normal(size=6);u=rng.normal(size=6)+1j*rng.normal(size=6)
a2,b2,c2=u@u,2*u@v,v@v+pp@pp; pt=v+(-b2+np.sqrt(b2*b2-4*a2*c2))/(2*a2)*u
th=[gen(i) for i in range(8)]+[Gr()]*8; Ff=sd_from(eta); d=phi_of(psi_of(Ff,th),th); D=dotv(pt,d)
H=[]
for l,kk in zip((l1,l2),k):
    ph=phi_of(psi_of(sd_from(l),th),th); L=lam_of(ph,kk,th); H.append((ph,L,Fm_of(L,kk,th)))
P=[dotv(pt,h[0]) for h in H]; aa=(P[0]*P[1]*D*D*0.5).coef(255)
def s42(i,j):
    FF=sum((H[i][2][al][n]*(q[m]*Ff[m,al]*k[j][n]) for m in range(4) for al in range(4) for n in range(4) if al!=n),Gr())
    return (FF*(-2/(q@q))*P[j]*D*(-1)).coef(255)
A,C=s42(0,1)/aa,s42(1,0)/aa
# gluing structure: coefficient of each (n1,n2) from prod (b xi1 - a xi2)_{AB} prod (xi1 xi2)_{CD}
xi=[[sum((gen(4*al+A_)*l[al] for al in range(2)),Gr()) for A_ in range(4)] for l in(l1,l2,eta)]
ang=lambda x,y:x[0]*y[1]-x[1]*y[0]; a_,b_=ang(l1,eta),ang(l2,eta)
PP=asym(0,1,.7)+asym(0,2,1.3j)+asym(0,3,-.4)+asym(1,2,.9)+asym(1,3,.2+1j)+asym(2,3,-1.1)
Y=sum((xi[2][e]*xi[2][f]*PP[e,f] for e in range(4) for f in range(4) if e!=f),Gr())
def st(n):
    t=Gr()
    for (A_,B_) in itertools.combinations(range(4),2):
        C_,D_=[x for x in range(4) if x not in(A_,B_)]; s_=eps4[A_,B_,C_,D_]
        X=xi[0][C_]*xi[1][C_]*xi[0][D_]*xi[1][D_]
        pick={4:xi[0][A_]*xi[0][B_]*b_**2,2:xi[1][A_]*xi[1][B_]*a_**2,3:(xi[0][A_]*xi[1][B_]+xi[1][A_]*xi[0][B_])*(-a_*b_)}[n]
        t=t+X*pick*(PP[C_,D_])
    return (t*Y).coef(255)
print('explicit DBI  (4,2)/a',A,' (2,4)/a',C); r=[st(4),st(3),st(2)]; print('ratios (4,2):(3,3):(2,4) =',np.array(r)/r[0],' sum',sum(r)/r[0])
assert abs(A-1)<1e-8 and abs(C-1)<1e-8 and abs(sum(r)/r[0])<1e-9

# --- my own version of the kappa^4 control: unfluxed D3, bulk leg exp(zeta Q-)tau with zeta = eta kappa^A
def kappa():
    l1,l2,t1,t2_,eta=sp(),sp(),sp(),sp(),sp(); k=[vec(l1,t1),vec(l2,t2_)]; pp=-(k[0]+k[1])
    v=rng.normal(size=6)+1j*rng.normal(size=6);u=rng.normal(size=6)+1j*rng.normal(size=6)
    a2,b2,c2=u@u,2*u@v,v@v+pp@pp; pt=v+(-b2+np.sqrt(b2*b2-4*a2*c2))/(2*a2)*u; p10=np.concatenate([pp,pt])
    th=[gen(i) for i in range(8)]+[Gr()]*8; z=[gen(8+A_)*(eps@eta)[al] for al in range(2) for A_ in range(4)]+[Gr()]*8
    H=[]
    for l,kk in zip((l1,l2),k):
        ph=phi_of(psi_of(sd_from(l),th),th); L=lam_of(ph,kk,th); H.append((ph,L,Fm_of(L,kk,th)))
    top=(1<<12)-1; T=sum((bil(th,G[4+a],z)*pt[a] for a in range(6)),Gr())*1j
    P=[dotv(pt,h[0])*1j for h in H]; q=[sum((bil(h[1],G[m],z)*pp[m] for m in range(4)),Gr())*1j for h in H]
    dot=sum((a*b for a,b in zip(H[0][0],H[1][0])),Gr())*(k[0]@k[1]); T2=T*T; T3=T2*T; T4=T2*T2
    E=Gr()
    for a in range(6):
        for n in range(4):
            B=bil(z,sum(p10[L]*G3(L,4+a,n) for L in range(10) if L not in(4+a,n)),z)*x
            for (i,j) in((0,1),(1,0)):
                for m in range(4):
                    if m!=n: E=E+H[i][2][m][n]*H[j][0][a]*B*(2j*k[j][m])
    R=np.array([(P[0]*P[1]*T4).coef(top)/24,(dot*T4).coef(top)/24,((P[0]*q[1]+P[1]*q[0])*T3).coef(top)/6,(q[0]*q[1]*T2).coef(top)/2,(E*T2).coef(top)/2])
    return R/R[0]
K4=kappa(); print('kappa^4 control',np.round(K4.real,6),' sum %.1e'%abs(K4.sum())); assert np.allclose(K4,[1,3,-4,4,-4],atol=1e-6)
# with tilt strength b and two-form strength e: flux sum = 3(b-1)+6(1-e), control = 3(b-1)+4(1-e). Both vanish only at b=e=1.
print('det of the two conditions in (b,e):',np.linalg.det([[3,-6],[3,-4]]))
print('all assertions passed')
