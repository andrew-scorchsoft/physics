"""Checks for UNIQUENESS.md (D431, lane B). Everything is pointwise algebra in the
chiral half-superspace of a D3: eight odd variables c (4D chirality +, 10D chirality +).
Run: python -B check_uniqueness.py   (a few seconds)"""
import itertools, math
import numpy as np
rng = np.random.default_rng(431)
TOL = 1e-8

# ---------- gamma matrices, tangent 0..3, normal 4..9 (Euclidean, complex momenta)
I2 = np.eye(2); s1 = np.array([[0,1],[1,0]],complex); s2 = np.array([[0,-1j],[1j,0]]); s3 = np.diag([1.,-1]).astype(complex)
def kron(*a):
    r = np.eye(1)
    for x in a: r = np.kron(r,x)
    return r
g4 = [kron(s2,s1),kron(s2,s2),kron(s2,s3),kron(s1,I2)]; g5 = kron(s3,I2)
r6 = [kron(s1,I2,I2),kron(s2,I2,I2),kron(s3,s1,I2),kron(s3,s2,I2),kron(s3,s3,s1),kron(s3,s3,s2)]; r7 = kron(s3,s3,s3)
G = [kron(a,np.eye(8)) for a in g4]+[kron(g5,a) for a in r6]
chi10 = np.real(np.diag(kron(g5,r7))); chi4 = np.real(np.diag(kron(g5,np.eye(8))))
for M in range(10):
    for N in range(10): assert np.allclose(G[M]@G[N]+G[N]@G[M],2*(M==N)*np.eye(32))
idx16 = np.where(chi10>0)[0]; pos = [i for i,j in enumerate(idx16) if chi4[j]>0]
C = None
for sym in (1,-1):
    X = np.eye(32,dtype=complex)
    for g in G:
        if np.allclose(g.T,sym*g): X = X@g
    Y = [(X@g)[np.ix_(idx16,idx16)] for g in G]
    if all(np.allclose(y,y.T) for y in Y) and any(abs(y).max()>.5 for y in Y): C = X
assert C is not None
W16 = np.zeros((10,10,10,16,16),complex)
for M,N,R in itertools.permutations(range(10),3):
    W16[M,N,R] = (C@G[M]@G[N]@G[R])[np.ix_(idx16,idx16)]
assert np.allclose(W16,-np.swapaxes(W16,3,4))
W8 = W16[:,:,:,pos][:,:,:,:,pos]
T = slice(0,4); P = slice(4,10)
# only omega^{abI} and omega^{IJK} survive on the preserved chiral half
assert np.allclose(W8[T,T,T],0) and np.allclose(W8[T,P,P],0)
assert abs(W8[T,T,P]).max()>.5 and abs(W8[P,P,P]).max()>.5

# ---------- Grassmann algebra on 8 generators
def gmul(a,b):
    r = {}
    for x,u in a.items():
        for y,v in b.items():
            if x&y: continue
            s = 0; t = x>>1
            while t: s += bin(t&y).count('1'); t >>= 1
            r[x|y] = r.get(x|y,0)+(-u*v if s&1 else u*v)
    return r
def quad(m):
    d = {}
    for i in range(8):
        for j in range(i+1,8):
            z = m[i,j]-m[j,i]
            if z!=0: d[(1<<i)|(1<<j)] = z
    return d
def gadd(*xs):
    r = {}
    for a in xs:
        for k,v in a.items(): r[k] = r.get(k,0)+v
    return r
top = lambda a: a.get(255,0)
S4 = [sum(1<<i for i in c) for c in itertools.combinations(range(8),4)]
def sgnpair(x,y):
    s = 0; t = x>>1
    while t: s += bin(t&y).count('1'); t >>= 1
    return -1 if s&1 else 1
# omega omega tensor contracted: psi(R)=R_{MNPQ} w^{MNR} w^{PQ}_R
def psi(R):
    out = {}
    for r in range(10):
        # sum over pairs: use an eigen-like split R=sum_i A_i (x) A_i by brute contraction
        RW = np.einsum('mnpq,pqab->mnab',R,W8[:,:,r])
        for m in range(10):
            for n in range(m+1,10):
                if abs(W8[m,n,r]).max()==0 or abs(RW[m,n]).max()==0: continue
                out = gadd(out,gmul(quad(2*W8[m,n,r]),quad(RW[m,n])))
    return out
pair = lambda a,b: top(gmul(a,b))

# ---------- on-shell linear gravitons
def nullpair(q=None,par=None):
    """complex null k and null e with k.e=0"""
    k = rng.normal(size=10)+1j*rng.normal(size=10)
    if par is not None: k[:4] = par
    # fix last component
    k[9] = np.sqrt(-(k[:9]@k[:9])+0j)
    e = rng.normal(size=10)+1j*rng.normal(size=10)
    e[9] = 0; e[9] = -(k@e)/k[9]
    f = rng.normal(size=10)+1j*rng.normal(size=10); f[9]=0; f[9] = -(k@f)/k[9]
    a,b,c = f@f,2*(e@f),e@e; x = (-b+np.sqrt(b*b-4*a*c+0j))/(2*a)
    e = e+x*f
    assert abs(k@k)+abs(e@e)+abs(k@e)<1e-9*(1+abs(e).max()**2+abs(k).max()**2)
    return k,e
def riem(k,e):
    F = np.outer(k,e)-np.outer(e,k); return np.einsum('mn,pq->mnpq',F,F)
k,e = nullpair(); R = riem(k,e); assert abs(np.einsum('mnmq',R)).max()<1e-9*abs(R).max()*100
# The q^4 wavefunction X=[Gamma^{MNR} Gamma^{PQ}_R R_{MNPQ}]_antisym lies in the image of zeta: kslash X=0
A2 = np.einsum('mnpq,mnrab,pqrcd->abcd',R,W16,W16,optimize=True)
X = A2+np.einsum('abcd->acdb',A2)+np.einsum('abcd->adbc',A2)
ks = C@sum(k[M]*G[M] for M in range(10)); kCinv = np.linalg.inv(C)
op = (sum(k[M]*G[M] for M in range(10))@kCinv)           # acts on lowered (C psi) index
allidx = np.zeros((32,16),complex); allidx[:] = 0
emb = np.zeros((32,16)); emb[idx16,range(16)] = 1
# lowered index lives on the chirality selected by C.Gamma: take that sub-block
best = min(abs(np.einsum('xa,abcd->xbcd',(op.T@emb) if f else (op@emb),X)).max() for f in (0,1))
assert best<1e-6*abs(X).max(), best
print('1. graviton wavefunction is transverse to kslash:',best/abs(X).max())

# ---------- tangent/normal tensors
eps = np.zeros((4,)*4)
for p in itertools.permutations(range(4)):
    eps[p] = round(np.linalg.det(np.eye(4)[list(p)]))
def weyl(R4):
    g = np.eye(4); Ric = np.einsum('acbc->ab',R4); s = np.trace(Ric)
    kn = lambda h: (np.einsum('ac,bd->abcd',g,h)+np.einsum('bd,ac->abcd',g,h)-np.einsum('ad,bc->abcd',g,h)-np.einsum('bc,ad->abcd',g,h))
    return R4-kn(Ric)/2+s/6*(np.einsum('ac,bd->abcd',g,g)-np.einsum('ad,bc->abcd',g,g)), Ric, s
def half(F,sg): return (F+sg*np.einsum('abcd,cd...->ab...',eps,F)/2)/2
def parts(R,sg):
    Cw,Ric,s = weyl(R[T,T,T,T]); S = np.einsum('aiaj->ij',R[T,P,T,P]); S0 = S-np.trace(S)/6*np.eye(6)
    return dict(Cm=half(Cw,sg),Rm=half(R[T,T,P,P],sg),S0=S0,Ric=Ric,s=s,R4=R[T,T,T,T],n1=R[T,T,T,P],n3=R[T,P,P,P],RN=R[T,T,P,P],RNN=R[P,P,P,P],S=S,n2=R[T,P,T,P])
dot = lambda a,b: np.sum(a*b)
def regress(rows,y):
    A = np.array(rows); y = np.array(y); sc = abs(A).max(0); sc[sc==0]=1
    rk = np.linalg.matrix_rank(A/sc,tol=1e-9); x,*_ = np.linalg.lstsq(A/sc,y,rcond=1e-11)
    return x/sc, abs(A/sc@x-y).max()/abs(y).max(), rk

# 2. two gravitons (and axiodilaton + two gravitons): generic tangent momenta, p2+p3 != 0
sgn = None
for sg in (1,-1):
    rows,y = [],[]
    for _ in range(30):
        R2,R3 = riem(*nullpair()),riem(*nullpair()); a,b = parts(R2,sg),parts(R3,sg)
        rows.append([dot(a['Cm'],b['Cm']),dot(a['Rm'],b['Rm']),dot(a['S0'],b['S0'])]); y.append(pair(psi(R2),psi(R3)))
    x,err,rk = regress(rows,y)
    if err<TOL: sgn = sg; NORM = x[0]; rat = x/x[0]; assert rk==3
assert sgn is not None
assert np.allclose(rat,[1,-1,1],atol=1e-7)
print('2. delta^8(Q)|_{tau h h} = N[|C-|^2 - |R_N-|^2 + S0^2], ratios',np.round(rat.real,9))
# 2b add every competitor: all other coefficients vanish and the fit is unique
rows,y = [],[]
for _ in range(40):
    R2,R3 = riem(*nullpair()),riem(*nullpair()); a,b = parts(R2,sgn),parts(R3,sgn)
    E4 = dot(a['R4'],b['R4'])-4*dot(a['Ric'],b['Ric'])+a['s']*b['s']
    rows.append([dot(a['Cm'],b['Cm']),dot(a['Rm'],b['Rm']),dot(a['S0'],b['S0']),E4,dot(a['n1'],b['n1']),dot(a['n3'],b['n3']),dot(a['Ric'],b['Ric']),a['s']*b['s'],dot(a['RNN'],b['RNN']),dot(a['n2'],b['n2'])])
    y.append(pair(psi(R2),psi(R3)))
x,err,rk = regress(rows,y)
assert rk==10 and err<TOL and np.allclose(x[3:]/x[0],0,atol=1e-7), (rk,err,x/x[0])
print('   Euler, R_abcI^2, R_aIJK^2, Ric^2, R^2, R_IJKL^2, R_aIbJ^2 coefficients:',np.round(abs(x[3:]/x[0]),10),'rank',rk)
# a deformation e'(tau) E4 leaves a residue no multiple of delta^8(Q) absorbs
yE = [r[3] for r in rows]; ysusy = [[v] for v in y]; _,errE,_ = regress(ysusy,yE); assert errE>.1
# 2c back-to-back kinematics p2=-p3 (B_{2,0}): which bosonic invariants can scattering at constant tau tell apart?
rows,y = [],[]
for _ in range(60):
    par = rng.normal(size=4)+1j*rng.normal(size=4)
    R2,R3 = riem(*nullpair(par=par)),riem(*nullpair(par=-par)); a,b = parts(R2,sgn),parts(R3,sgn)
    E4 = dot(a['R4'],b['R4'])-4*dot(a['Ric'],b['Ric'])+a['s']*b['s']
    rows.append([dot(a['R4'],b['R4']),dot(a['Ric'],b['Ric']),a['s']*b['s'],dot(a['RN'],b['RN']),dot(a['S'],b['S']),dot(a['n1'],b['n1']),dot(a['n3'],b['n3']),dot(a['RNN'],b['RNN']),dot(a['n2'],b['n2']),E4])
    y.append(2*pair(psi(R2),psi(R3))/NORM)
A = np.array(rows); y = np.array(y)
E4amp = abs(A[:,9]).max()/abs(A[:,0]).max(); assert E4amp<1e-9
sv = np.linalg.svd(A[:,:9]/abs(A[:,:9]).max(0),compute_uv=False)
null = np.linalg.svd(A[:,:9])[2][np.linalg.matrix_rank(A[:,:9],tol=1e-7*np.linalg.norm(A[:,:9])):]
bbg = A[:,0]-2*A[:,1]-A[:,3]+2*A[:,4]
print('   B_{2,0}: Euler amplitude',E4amp,'; rank of 9 bosonic squares',9-len(null),'; BBG (2.14) error',abs(bbg-y).max()/abs(y).max())
assert abs(bbg-y).max()<1e-7*abs(y).max()
assert len(null)>=1
print('   invisible combinations (Riem^2,Ric^2,R^2,RN^2,S^2,R_abcI^2,R_aIJK^2,R_IJKL^2,R_aIbJ^2):'); print(np.round(null.conj().real,4))
# D429 normal-jet wave: h_12=cos(mt) sin(my); at y=0 psi must vanish while R_abcI^2 does not
m = 1.3; tt = .7; tot = np.zeros((10,)*4,complex); h = np.zeros((10,10)); h[1,2]=h[2,1]=1
for st in (1,-1):
    for sy in (1,-1):
        kk = np.zeros(10,complex); kk[0] = 1j*(1j*st*m)*(-1)*1; kk[0] = st*m*1.0; kk[4] = sy*m*1j  # x0 real Euclid slice, normal dependence exponential->sin by continuation
        amp = np.exp(1j*st*m*tt)/2*(sy/2)
        K2 = np.einsum('m,p->mp',kk,kk)
        tot += amp*(np.einsum('mp,nq->mnpq',K2,h)-np.einsum('np,mq->mnpq',K2,h)-np.einsum('mq,np->mnpq',K2,h)+np.einsum('nq,mp->mnpq',K2,h))
ps = psi(tot); n1 = dot(tot[T,T,T,P],tot[T,T,T,P])
assert max([abs(v) for v in ps.values()]+[0])<1e-10 and abs(n1)>1e-2
print('   D429 wave: psi=0 but R_abcI^2 =',n1)

# 3. axiodilaton + four displacements: V-=top (W.W)^2, W_ab={K^I,b^I}_ab, pointwise in K
def shapes(n=6):
    K = rng.integers(-3,4,size=(n,4,4)).astype(float); K = K+np.swapaxes(K,1,2)
    for a in range(n): K[a,3,3] = -(K[a,0,0]+K[a,1,1]+K[a,2,2])
    if n<6: K = np.concatenate([K,np.zeros((6-n,4,4))])
    return K
b8 = W8[T,T,P]            # b^I_{ab}: antisymmetric 8x8
bsd = np.einsum('abcd,cdi...->abi...',eps,b8)/2
CH = 1 if np.allclose(bsd,b8) else -1; assert np.allclose(bsd,CH*b8); assert CH==sgn
def Vmin(K,b=b8):
    Wab = np.einsum('iac,cbixy->abxy',K,b)+np.einsum('acixy,icb->abxy',b,K)
    assert np.allclose(Wab,-np.swapaxes(Wab,0,1))
    WW = {}
    for a in range(4):
        for c in range(a+1,4): q = quad(Wab[a,c]); WW = gadd(WW,gmul(q,q))
    return WW, top(gmul(WW,WW))
def inv(K):
    tr = np.einsum('iab,jab->ij',K,K); S = np.einsum('iac,icb->ab',K,K)
    Ge = np.sum(tr*tr); Te = np.trace(S@S); He = np.einsum('iab,jbc,icd,jda->',K,K,K,K); U = np.trace(S)**2
    R4 = np.einsum('iac,ibd->abcd',K,K)-np.einsum('iad,ibc->abcd',K,K)
    RN = np.einsum('iac,jbc->abij',K,K)-np.einsum('ibc,jac->abij',K,K)
    oT = np.einsum('abcd,abxy,cdxy->',eps,R4,R4)/2
    oN = np.einsum('abcd,abxy,cdxy->',eps,RN,RN)/2
    Cw,_,_ = weyl(R4); S0 = tr-np.trace(tr)/6*np.eye(6)
    chir = dot(half(Cw,sgn),half(Cw,sgn))-dot(half(RN,sgn),half(RN,sgn))+dot(S0,S0)
    return Ge,Te,He,U,oT,oN,chir
rows,y = [],[]
for _ in range(25):
    K = shapes(); i = inv(K); rows.append(i); y.append(Vmin(K)[1])
A = np.array(rows); y = np.array(y); c4 = (y/A[:,6]); assert np.allclose(c4,c4[0],rtol=1e-8)
print('3. V-(K) = const x [|C-|^2-|R_N-|^2+S0^2](K), same ratios as two gravitons')
yn = y/c4[0]
sT = A[0,5]/A[0,4]; assert np.isclose(abs(sT),1) and np.allclose(A[:,5],sT*A[:,4]); print('   eps R_N R_N / eps R_T R_T =',sT)  # p1(T)+p1(N)=0 pointwise
x,err,rk = regress(A[:,:5],yn); print('   on {G,T,H,U,odd}:',np.round(x.real,9),'rank',rk,'err',err)
assert rk==5 and err<TOL
# V- = (1/2)[4(G-T)] + (odd)/2 ; Euler E4=2G-2H-4T+U would need H and U
assert np.allclose(x[:4],[2,-2,0,0],atol=1e-8) and abs(x[4])>.1
# e(tau)E4 is not of this form
_,errE,_ = regress([[v] for v in yn],2*A[:,0]-2*A[:,2]-4*A[:,1]+A[:,3]); assert errE>.1

# 4. calibrated surfaces: one chirality switches off
def holo(n):
    Ks = []; dens = np.zeros((2,2,2,2),complex); hs = []
    for _ in range(n):
        h = rng.normal(size=(2,2))+1j*rng.normal(size=(2,2)); h = h+h.T; hs.append(h)
        Pm = np.zeros((2,4),complex); Pm[0,0]=1; Pm[0,1]=1j; Pm[1,2]=1; Pm[1,3]=1j
        Q = Pm.T@h@Pm; Ks += [Q.real,Q.imag]
    while len(Ks)<6: Ks.append(np.zeros((4,4)))
    return np.array(Ks),hs
def chern(hs):
    hs = np.array(hs); FT = -np.einsum('aik,ajl->ijkl',hs,hs.conj()); FN = np.einsum('amk,bml->abkl',hs,hs.conj())
    w = lambda a,b: a[0,0]*b[1,1]+a[1,1]*b[0,0]-a[0,1]*b[1,0]-a[1,0]*b[0,1]
    def c2(F):
        n = len(F); t = sum(F[i,i] for i in range(n)); return (w(t,t)-sum(w(F[i,j],F[j,i]) for i in range(n) for j in range(n)))/2
    return (c2(FT)-c2(FN)).real
for n in (1,2,3):
    K,hs = holo(n); i = inv(K); ev = 4*(i[0]-i[1]); vm = Vmin(K)[1]/c4[0]; vp = ev-vm
    lo,hi = sorted([abs(vm),abs(vp)]); assert lo<1e-8*hi
    assert abs(ev/chern(hs)-32)<1e-7
    print('4. codim',n,': V+/V- =',lo/hi,' even part/(c2T-c2N) =',ev/chern(hs))

# 5. K3: Ricci-flat self-dual tangent curvature. Only one of C+,C- is present.
def antiself(sg):
    B = [half(np.array(M,float),sg) for M in ([[0,1,0,0],[-1,0,0,0],[0,0,0,0],[0,0,0,0]],[[0,0,1,0],[0,0,0,0],[-1,0,0,0],[0,0,0,0]],[[0,0,0,1],[0,0,0,0],[0,0,0,0],[-1,0,0,0]])]
    M = rng.normal(size=(3,3)); M = M+M.T; M -= np.trace(M)/3*np.eye(3)
    R = np.zeros((10,)*4); R[T,T,T,T] = sum(M[i,j]*np.einsum('ab,cd->abcd',B[i],B[j]) for i in range(3) for j in range(3)); return R
for sg in (1,-1):
    R = antiself(sg); assert abs(np.einsum('mnmq',R)).max()<1e-12
    v = pair(psi(R),psi(R))/NORM; r2 = dot(R,R)
    print('5. K3 chirality',sg,': V-/Riem^2 =',np.round((v/r2).real,10)); assert abs(v/r2-(1 if sg==sgn else 0))<1e-8

# 6. superspace volume: Qbar^8 on theta-monomials. Four displacements: harmless (equals the F-term).
def sig(n):  # antisymmetric 4x4 for a six-vector, from normal-gamma block
    M = sum(n[i]*b8[0,1,i] for i in range(6)); return M
def rnd(n): return rng.normal(size=n)+1j*rng.normal(size=n)
def antis(v):
    a = np.zeros((4,4),complex); (a[0,1],a[0,2],a[0,3],a[1,2],a[1,3],a[2,3]) = v; return a-a.T
def der(F,row):   # odd derivation sum row[i] d/dtheta_i
    r = {}
    for x,v in F.items():
        for i in range(len(row)):
            if row[i]!=0 and x>>i&1:
                s = bin(x&((1<<i)-1)).count('1'); r[x^(1<<i)] = r.get(x^(1<<i),0)+(-v if s&1 else v)*row[i]
    return r
def mono(vs):
    F = {0:1}
    for l,v in enumerate(vs):
        a = antis(v); F = gmul(F,{(1<<(4*l+i))|(1<<(4*l+j)):2*a[i,j] for i in range(4) for j in range(i+1,4)})
    return F
pf = lambda v,w: v[0]*w[5]-v[1]*w[4]+v[2]*w[3]+v[3]*w[2]-v[4]*w[1]+v[5]*w[0]
def Qb8(F,lt):
    n = len(lt)
    for ad in range(2):
        for I in range(4):
            row = np.zeros(4*n,complex)
            for l in range(n): row[4*l+I] = lt[l][ad]
            F = der(F,row)
    return F.get(0,0)
rows,y = [],[]
lt = [rnd(2) for _ in range(4)]; br = lambda i,j: lt[i][0]*lt[j][1]-lt[i][1]*lt[j][0]
for _ in range(8):
    vs = [rnd(6) for _ in range(4)]; perms = [(0,1,2,3),(0,2,1,3),(0,3,1,2)]
    y.append(Qb8(mono(vs),lt)); rows.append([pf(vs[i],vs[j])*pf(vs[k],vs[l]) for i,j,k,l in perms])
x,err,rk = regress(rows,y); q = [br(i,j)*br(k,l) for i,j,k,l in perms]
# Bose-symmetric singlet (phi.phi)^2 sums over contraction channels: project on it
assert err<TOL and rk==3
print('6. Qbar^8(phi^4) nonzero:',abs(x).max(),' three displacements:',Qb8(mono([rnd(6) for _ in range(3)]),lt[:3]))
assert abs(Qb8(mono([rnd(6) for _ in range(3)]),lt[:3]))==0
# with both an axiodilaton and its conjugate present, Qbar^8(eta2^8 phi^3) contains det(xi~_2) phi^3, det^2=(p_perp^2)^4
pv = rnd(6); p2 = pf(pv,pv)/2; Pm = np.kron(np.array([[0,1],[-1,0]]),antis(pv)); assert abs(np.linalg.det(Pm)-p2**4)<1e-8*abs(p2)**4
print('   det(eps x p_perp) = (p_perp^2)^4: the mixed volume fails the displacement theorem')
print('ALL CHECKS PASS')
