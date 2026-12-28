"""Referee 1: the 8 of SU(3) has a mode below the bound on the whole flag-space curve. Needs numpy, sympy, python-flint. About 40 s.
   python -B referee-1-flag8.py          check the two formulas for rho(u) in random finite fields, then count real roots exactly
   python -B referee-1-flag8.py fit      rebuild both formulas from exact rational values (about 3 min)
Operator built from scratch in the coframe lambda^a with metric diag(A); no code shared with B_kk.py.
Fields are tensors with coefficients linear in x=Ad(g^-1)X, so e_a x^I=-f^I_{aK} x^K. T8 is rescaled to make every f an integer."""
import sys, random, time, math
import numpy as np, itertools, sympy as sp
f=np.zeros((9,9,9),int)
def setf(i,j,k,v,w=None):
    f[i,j,k]=v; f[i,k,j]=-v
for i,j,k in [(1,5,4),(1,3,6),(2,4,6),(2,3,5),(3,4,7),(5,7,6)]:
    for a,b,c in [(i,j,k),(j,k,i),(k,i,j)]: setf(a,b,c,1)
for a,b,c in [(1,2,7),(2,7,1),(7,1,2)]: setf(a,b,c,2)
# T8'=T8/sqrt3: f^3_{48'}=1, f^4_{8'3}=1, f^{8'}_{34}=3, same for 5,6
for a,b in [(3,4),(5,6)]: setf(a,b,8,1); setf(b,8,a,1); setf(8,a,b,3)
f=f[1:,1:,1:]
J=np.einsum('mij,lmk->lijk',f,f); assert not (J+J.transpose(0,2,3,1)+J.transpose(0,3,1,2)).any()
wt=[1]*7+[3]        # invariant norm of x: x8'=sqrt3 x8
# conjugation: signs with f invariant, -1 on the Cartan part
sg=[s for s in itertools.product((1,-1),repeat=6) if all(f[k,i,j]==0 or (s+(-1,-1))[k]*(s+(-1,-1))[i]*(s+(-1,-1))[j]==1 for k in range(8) for i in range(8) for j in range(8))]
SG=np.array(sg[0]+(-1,-1))
dx=-f.transpose(1,0,2)   # dx[a][I,K]: e_a x^I = dx[a][I,K] x^K
def sparse_basis(k,sym):
    """T-invariant tensors of rank k (sym: 's' or 'a'), split by conjugation parity. returns {+1:[arrays],-1:[...]} integer arrays [I,a..]"""
    if sym=='s': comps=[(a,b) for a in range(6) for b in range(a,6)]
    else: comps=list(itertools.combinations(range(6),k))
    def full(c):
        t=np.zeros((6,)*k,int)
        if sym=='s': t[c]=1; t[c[::-1]]=1
        else:
            for p in itertools.permutations(range(k)): t[tuple(c[i] for i in p)]=round(np.linalg.det(np.eye(k)[list(p)]))
        return t
    F=[full(c) for c in comps]; un=[(I,n) for I in range(8) for n in range(len(comps))]; out={1:[],-1:[]}
    def par(u): 
        p=SG[u[0]]
        for a in comps[u[1]]: p*=SG[a]
        return p
    for P in (1,-1):
        us=[u for u in un if par(u)==P]; rows=[]
        for al in (6,7):
            cols=[]
            for I,n in us:
                # field = x^I F_n ; T-invariance: e_al(x^I) F - rotation = 0 with L_{T_al} lambda^a = -f^a_{al b} lambda^b
                R=np.zeros((8,)+(6,)*k,int)
                for K in range(8): R[K]+=dx[al][I,K]*F[n]
                for r in range(k): R[I]+=np.moveaxis(np.tensordot(F[n],-f[:6,al,:6],axes=([r],[0])),-1,r)
                cols.append(R.reshape(-1))
            M=np.array(cols).T; rows.append(M[np.abs(M).sum(1)>0])
        M=sp.Matrix(np.vstack(rows).tolist())
        for v in M.nullspace():
            v=v*sp.ilcm(*[sp.Rational(x).q for x in v]); T=np.zeros((8,)+(6,)*k,int)
            for x,(I,n) in zip(v,us): T[I]+=int(x)*F[n]
            out[P].append(T)
    return out
BS=sparse_basis(2,'s'); B3=sparse_basis(3,'a'); B2=sparse_basis(2,'a'); B1=sparse_basis(1,'a')
def obj(x): return np.array(x,dtype=object)
ES=np.einsum
def build(A3,f1,f2,P,mu=None,num=float):
    """A3=(A1,A2,A3). returns Q=N(M) , N, C on the raw invariant basis of parity P, and 4/L^2"""
    A=[A3[0]]*2+[A3[1]]*2+[A3[2]]*2; one=A3[0]/A3[0]; Ai=obj([one/a for a in A]); A=obj(A); fo=f[:6,:6,:6]  # f[c,a,b]
    low=obj(np.zeros((6,6,6),int))   # C_abc=f^c_ab A_c
    low=ES('cab,c->abc',fo.astype(object),A)
    G3=(low-ES('bca->abc',low)+ES('cab->abc',low))/(2*one)   # <D_a e_b,e_c>
    Gam=ES('abc,c->abc',G3,Ai)     # D_a e_b = Gam[a,b,c] e_c
    D_=dx[:6].astype(object)
    DN=[tuple(int(i) for i in x) for x in np.argwhere(dx[:6])]; GN=[(a,b,c) for a in range(6) for b in range(6) for c in range(6) if fo[c,a,b] or fo[a,b,c] or fo[b,c,a]]
    def nab(T):                      # T[I,b1..bk] lower indices -> [I,a,b1..]
        k=T.ndim-1; r=np.zeros((T.shape[0],6)+T.shape[1:],dtype=object)
        for a,I,K in DN: r[K,a]=r[K,a]+int(D_[a,I,K])*T[I]
        for a,b,c in GN:
            for q in range(k):
                sl=(slice(None),a)+(slice(None),)*q+(b,); st=(slice(None),)+(slice(None),)*q+(c,)
                r[sl]=r[sl]-Gam[a,b,c]*T[st]
        return r
    def up(T,ax): sh=[1]*T.ndim; sh[ax]=6; return T*Ai.reshape(sh)
    def div(T): return ES('Kaa...->K...',up(nab(T),1))
    def d(T):   # exterior derivative of a k-form from antisymmetrised nabla
        k=T.ndim-1; n=nab(T); r=n
        for q in range(1,k+1): r=r-n.swapaxes(1,1+q)
        return r
    # flux: omega=w1 j1+w2 j2+w3 j3, j1=l12, j2=-l34, j3=l56 ; G=*omega
    w=(f1,f2,-(f1+f2)); vol=lambda a:A3[a]; G=np.zeros((6,)*4,dtype=object)
    j=[(0,1,1),(2,3,-1),(4,5,1)]; al2=A3
    for a in range(3):
        b,c=[x for x in range(3) if x!=a]; co=w[a]*j[a][2]*al2[b]*al2[c]/al2[a]
        idx=(j[b][0],j[b][1],j[c][0],j[c][1])
        for p in itertools.permutations(range(4)): G[tuple(idx[i] for i in p)]+=co*round(np.linalg.det(np.eye(4)[list(p)]))
    Gu1=G*Ai.reshape(1,6,1,1); Gu=ES('mpqr,p,q,r->mpqr',G,Ai,Ai,Ai)      # last three up
    GG=ES('mpqr,npqr->mn',G,Gu); G2=ES('mm,m->',GG,Ai); g=np.diag(A)
    Guu=ES('mpqr,m->mpqr',Gu,Ai)
    def op(t,c):
        # returns (M^2 t, M^2 c, con1, con2)
        h=ES('Kmm,m->K',t,Ai); n1=nab(t); lap=div(n1)
        X=n1.swapaxes(1,2)            # X[K,p,m,n]=D_m t_pn
        Y=div(X); Y=Y+Y.swapaxes(1,2) # 2 D^p D_(m t_n)p
        hh=nab(nab(h.reshape(8)))     # D_a D_b h
        dc=d(c); tu=ES('Kpq,p,q->Kpq',t,Ai,Ai)
        # delta of S=(1/12)G_mpqr G_n^pqr -(1/144) g G^2
        a1=ES('Kmpqr,npqr->Kmn',dc,Gu); dGG=a1+a1.swapaxes(1,2)-3*ES('mpqr,npQR,KqQ,r,R->Kmn',np.moveaxis(G,1,1),G,tu,Ai,obj([1]*6)) if False else None
        # variation of inverse metrics: G_mpqr G_nPQR g^pP g^qQ g^rR -> -3 G_mpqr G_nP^{qr} t^{pP}
        Gq=ES('npqr,q,r->npqr',G,Ai,Ai)
        dGG=a1+a1.swapaxes(1,2)-3*np.tensordot(tu,GP(G,Gq),axes=([1,2],[1,3]))
        dG2=2*ES('Kmpqr,mpqr->K',dc,Guu)-4*ES('KmM,mM->K',tu,GG)
        dS=dGG/(12*one)-(t*G2+ES('mn,K->Kmn',g,dG2))/(144*one)
        Mt=-lap+Y+hh*2/(3*one)-2*dS
        tG=np.zeros((8,)+(6,)*4,dtype=object); tm=ES('Kmr,r->Kmr',t,Ai); b=np.tensordot(tm,G,axes=([2],[0]))
        tG=b-b.swapaxes(1,2)-b.swapaxes(1,3)-b.swapaxes(1,4)
        H=dc-ES('K,mnpq->Kmnpq',h,G)/(3*one)-tG
        Mc=-div(H)
        con1=div(t)+nab(h.reshape(8))/(3*one)-ES('Knpq,mnpq->Km',c,Gu)/(6*one); con2=div(c)
        return Mt,Mc,con1,con2
    bt=[x.astype(object)*one for x in BS[P]]; Pc=P*1
    # c has the same conjugation parity up to the parity of G (G is even: it contains l1234 with sign +)
    bc=[x.astype(object)*one for x in B3[Pc]]; W=obj([one*w.p/w.q if hasattr(w,'p') else one*w for w in map(sp.Rational,wt)])
    z2=np.zeros((8,6,6),dtype=object)+0*one; z3=np.zeros((8,6,6,6),dtype=object)+0*one
    imgs=[op(b,z3) for b in bt]+[op(z2,b) for b in bc]
    wt2=W.reshape(8,1,1)*Ai.reshape(1,6,1)*Ai.reshape(1,1,6); wt3=wt2[...,None]*Ai.reshape(1,1,1,6)
    def ip2(a,b):
        m=a!=0; return (a[m]*b[m]*wt2[m]).sum() if m.any() else 0*one
    def ip3(a,b):
        m=a!=0; return (a[m]*b[m]*wt3[m]).sum() if m.any() else 0*one
    def ip1(a,b): return ES('Km,Km,K,m->',a,b,W,Ai)
    tr=lambda t:ES('Kmm,m->K',t,Ai)
    n=len(imgs); nt=len(bt); Q=np.zeros((n,n),dtype=object); N=np.zeros((n,n),dtype=object)+0*one
    for i in range(n):
        for k in range(n):
            if i<nt: Q[i,k]=ip2(bt[i],imgs[k][0])+(tr(bt[i])*tr(imgs[k][0])*W).sum()/(3*one)
            else: Q[i,k]=ip3(bc[i-nt],imgs[k][1])/(3*one)
            if i<nt and k<nt: N[i,k]=ip2(bt[i],bt[k])+(tr(bt[i])*tr(bt[k])*W).sum()/(3*one)
            if i>=nt and k>=nt: N[i,k]=ip3(bc[i-nt],bc[k-nt])/(3*one)
    b1=[x.astype(object) for x in B1[P]]; b2=[x.astype(object) for x in B2[P]]
    C=[[ip1(b,imgs[k][2]) for k in range(n)] for b in b1]+[[ip2(b,imgs[k][3]) for k in range(n)] for b in b2]
    return Q,N,obj(C),G2/(144*one),nt
_gp={}
def GP(G,Gq): return np.tensordot(G,Gq,axes=([2,3],[2,3]))   # [m,p,n,P]

import flint
from fractions import Fraction
from flint import arb, arb_mat, fmpq, fmpq_poly, nmod, nmod_mat, nmod_poly, ctx
ctx.prec=600
# numerator of rho_s(u)*(u-48)^7*(u^2-16u+928)^12, highest power first, and its overall denominator.  s=4 and s=4.45
NUM={"4":([-6722448425,3715197489080,-1002586526600736,
174656442446601472,-22007681888075068416,2141014399172266860544,
-168208009814669333135360,11039003153072015393685504,-621032136273526068417134592,
30545761161471511665942986752,-1333397761191898492843260379136,52265502790999454759700811218944,
-1856661901210325093781499728101376,60216108754117270117490825988407296,-1793637522476449305128277334829301760,
49301671463458644361229851306036822016,-1255102788631875381062604067509274411008,29671328743252014332565567691940557750272,
-652386840632615592459822422100635727953920,13345302570323923424107081814056513939963904,-253749585021424701672834045929225187045146624,
4473521322682585459503410012900850776150114304,-72822553591053049573541186743093120906741940224,1088017235941660128963526788262750629423826862080,
-14792199731699251168811783400516409330846033510400,180949564177571786736512148512171382781456347561984,-1960258281527045625611473558624904153122369796308992,
18390463086081111992100136288339989248364881169612800,-144511596480399698585624461636878483194721765012013056,899816289708070176851069431870978399712436894102978560,
-3974646062019059350878769231833140967409355499738497024,9417936160526773137968214267638944949069118534332710912],1),
"4.45":([-426034640413586909629961454352319,235531913427124024961738230079975792,-63773680963133346731527458683067238272,
11139964092698275261361026486425331523584,-1402998978855139238253264355738746717960192,135787787383968789495247977587511828815183872,
-10556355917593652356273848391007051100142567424,681589759611450053166319330550182603610212270080,-37494480833383217767660837672472405897614369751040,
1791289901146083049611614732249746407989686199910400,-75392395729008107280102600404764788638287993663127552,2825946979252134546426267089981853108472361869981515776,
-95126120212889957947386069645336712306908807420388048896,2894330942728333041301559129449563017969707297874548621312,-80016922911520753834825346025711170974891649089241450807296,
2018968959708649469161772855920734131409098596879656764309504,-46681040653465314908059664772494136855542334997378537290203136,993184716272768941464335121397355867939182188624457839855796224,
-19534953015766684785919235520203546696656680423306251926868328448,357117409047369289362518326718358947335604090160246326222403928064,-6105645527070538292391457276713118431344902109014689745919019057152,
98191532262766543622989764299353366320234440137808684952101880594432,-1491359234374192292298371881527434081889837342511133312976915942866944,21384866506200285144047225203560634474044852264460382299201539552575488,
-287216572487307480147566018921318778819271677793245379071722140429451264,3563042325552604053016383654478041103568807463404542179639428388206149632,-39860692900906894842434117249963411578412694749031072185315052733146857472,
390212851076277031274466163210089792901962464599476064368117248026669481984,-3202853773556278641676598164505933357970685734940646516620673459961125142528,20630647854190132164055775297965075381003577834628294429836426555590845661184,
-91497505601109289040462901778565317417341002973466247032087059342671420063744,200853709182197627420967474405197173219426406151178920393795590991729412538368],68719476736000000000000)}
SH={"4":(1,1),"4.45":(89,80)}
def fluxes(A):
    a1,a2,a3=A      # 2610.08939, solution for f1^2, f2^2, f1 f2
    q1=2*a1/(3*a2*a3)*(a2**2-5*a1**2+a3**2-6*a2*a3+12*a1*(a2+a3)); q2=2*a2/(3*a1*a3)*(a1**2-5*a2**2+a3**2-6*a1*a3+12*a2*(a1+a3))
    q3=1/(3*a1*a2*a3)*(5*(a1**4+a2**4)-(12*a1**2+12*a2**2+2*a1*a2)*a1*a2-6*(2*a1**3+2*a2**3-(a1+a2)*a1*a2)*a3-6*a1*a2*a3**2+12*(a1+a2)*a3**3-5*a3**4)
    return q1,q2,q3
def e23(u): return (u*u-8*u+720)/(4*(u*u+512)), (u-26)*(u*u-88*u+2800)/(54*(u-48)*(u*u+512))   # with A1+A2+A3=1
def bordered(Q,C,zero):
    n,m=len(Q),len(C); B=[[zero]*(n+m) for _ in range(n+m)]
    for i in range(n):
        for j in range(n): B[i][j]=Q[i,j]
        for k in range(m): B[i][n+k]=B[n+k][i]=C[k,i]
    return B
def finite_field_check(tests=6):
    random.seed(2026); done=0
    while done<tests:
        p=random.getrandbits(61)|(1<<60)|1
        if not flint.fmpz(p).is_prime(): continue
        for _ in range(200):
            u=nmod(random.randrange(p),p); e2,e3=e23(u); fac=nmod_poly([int(-e3),int(e2),-1,1],p).factor()[1]
            if len(fac)!=3 or any(g.degree()!=1 for g,_ in fac): continue
            A=[-g[0]/g[1] for g,_ in fac]; q1,q2,q3=fluxes(A); assert q3*q3==q1*q2     # the curve really is Sigma=0
            rt=nmod_poly([int(-q1),0,1],p).factor()[1]
            if len(rt)==2: break
        else: continue
        f1=-rt[0][0][0]; Q,N,C,m4,nt=build(A,f1,q3/f1,-1)
        mk=lambda M:nmod_mat(len(M),len(M[0]),[int(x)%p for r in M for x in r],p); keep=[]
        for i in range(len(C)):
            if mk(C[keep+[i]]).rank()==len(keep)+1: keep.append(i)
        C=C[keep]; n=len(Q)-len(C); base=mk(bordered(N,C,0)).det(); res=[]
        X,nul=mk(C).nullspace(); X=X.table(); K=mk([[X[i][j] for j in range(nul)] for i in range(len(Q))]); QK=mk(Q)*K; S=K.transpose()*QK
        zero=lambda T:all(int(x)==0 for x in T.entries()); assert nul==n and zero(S-S.transpose()) and zero(mk(C)*mk(N).solve(QK))   # self-adjoint; keeps the constraints
        for s,(num,d) in NUM.items():
            r=mk(bordered(Q+N*(m4*SH[s][0]/SH[s][1]),C,0)).det()/base/m4**n; v=nmod(0,p)
            for c in num: v=v*u+c
            res.append(bool(r==v/d/((u-48)**7*(u*u-16*u+928)**12)))
        done+=1; print('prime',p,'physical modes',n,'formulas hold (s=4, 4.45):',res,flush=True); assert all(res)
def signs():
    u=sp.symbols('u'); print('allowed u: [8,%.4f] and [%.4f,infinity)'%(36-4*31**.5,36+4*31**.5))
    for s,(num,d) in NUM.items():
        P=sp.Poly(num,u); print('s=',s,'degree',P.degree(),'real roots of numerator in [8,14]:',P.count_roots(8,14),'in [58,oo):',P.count_roots(58,None),
          'sign of rho at u=8, 13, 59, 10^6:',[int(sp.sign(P.eval(x)*(x-48))) for x in (8,13,59,10**6)])
def fit():
    F=lambda x:fmpq(x.numerator,x.denominator); vals={s:{} for s in NUM}
    for U in range(59,100):
        u=fmpq(U); e2,e3=e23(u); A=[arb(x.real) for x,_ in fmpq_poly([-e3,e2,-1,1]).complex_roots()]; q1,q2,q3=fluxes(A); assert q1>0 and q2>0
        Q,N,C,m4,nt=build(A,q1.sqrt(),q2.sqrt()*(1 if q3>0 else -1),-1); Cf=np.array([[float(arb(x).mid()) for x in r] for r in C]); keep=[]
        for i in range(len(C)):
            if np.linalg.matrix_rank(Cf[keep+[i]],tol=1e-9)==len(keep)+1: keep.append(i)
        C=C[keep]; n=len(Q)-len(C); D=lambda X:arb_mat([[arb(x) for x in r] for r in bordered(X,C,arb(0))]).det(); base=D(N)
        for s in NUM:
            r=D(Q+N*(m4*fmpq(*SH[s])))/base/m4**n; man,ex=r.mid().man_exp(); y=Fraction(int(man))*Fraction(2)**int(ex); h0,h1,k0,k1=0,1,1,0
            while True:                       # simplest rational inside the ball
                q=y.numerator//y.denominator; h0,h1=h1,q*h1+h0; k0,k1=k1,q*k1+k0
                if (r-arb(fmpq(h1,k1))).contains(0): break
                y=1/(y-q)
            vals[s][U]=fmpq(h1,k1)*(u-48)**7*(u*u-16*u+928)**12
    for s,v in vals.items():
        P=fmpq_poly([0]); W_=fmpq_poly([1])
        for i,(x,y) in enumerate(v.items()):
            c=(y-P(fmpq(x)))/W_(fmpq(x)); P+=c*W_; W_*=fmpq_poly([-x,1])
        num,d=NUM[s]; print('s=',s,len(v),'exact points, fitted degree',P.degree(),'equals the stored formula:',P==fmpq_poly([fmpq(c,d) for c in num[::-1]]))
def masses(s1,s2):
    from scipy.linalg import eigh
    A=(1/s1,1/s2,1.); q1,q2,q3=fluxes(A); out=[]
    for P in (1,-1):
        Q,N,C,m4,nt=build(A,q1**.5,q2**.5*(1 if q3>0 else -1),P,num=float); Q,N,C=[np.array(x,float) for x in (Q,N,C)]; _,s,vh=np.linalg.svd(C); K=vh[(s>1e-6).sum():].T; q=K.T@Q@K
        assert abs(q-q.T).max()<1e-9; out+=list(eigh((q+q.T)/2,K.T@N@K)[0]*4/m4)
    return np.sort(out)
if __name__=='__main__':
    if len(sys.argv)>1: fit(); sys.exit()
    r=33**.5; print('KE point m^2L^2 in the 8:',masses(2.,2.).round(5),' 30-6*sqrt33 =',round(30-6*r,5)); print('s=(4,4):',masses(4.,4.).round(5),' 40-8*sqrt33 =',round(40-8*r,5))
    finite_field_check(); signs()
