"""D367 section 4b repair: the unpaired modulus in the actual light multiplet.

Conventions: charged fields integrated out of SWY (2.26).  With xi = D-F the
result is T = h^2/(h^2 + (xi+N)^2), h = chi.chi, N^c = (lam sigma^c eps chibar lam)/h.
(The size of N can be absorbed in lam.)  Nothing here tests the string vertices.
"""
import itertools, numpy as np
rng=np.random.default_rng(5)
def ok(name,c):
    print(('PASS ' if c else 'FAIL ')+name); assert c

# ---------- 1. abstract pairs: {Q,K}=N and the closed = exact + P(phi,F,g) step
# monomials in a superalgebra: dict {(tuple of (gen,power) even, tuple odd): coeff}
class S(dict):
    def add(s,k,v):
        s[k]=s.get(k,0)+v
        if s[k]==0: del s[k]
def mul(a,b):
    r=S()
    for (e1,o1),c1 in a.items():
        for (e2,o2),c2 in b.items():
            if set(o1)&set(o2): continue
            o=list(o1+o2); sg=1
            for i in range(len(o)):
                for j in range(len(o)-1-i):
                    if o[j]>o[j+1]: o[j],o[j+1]=o[j+1],o[j]; sg=-sg
            d=dict(e1)
            for g,p in e2: d[g]=d.get(g,0)+p
            r.add((tuple(sorted(d.items())),tuple(o)),sg*c1*c2)
    return r
def gen(n,odd): return S({(((),(n,)) if odd else (((n,1),),())):1})
def plus(a,b,s=1):
    r=S(a)
    for k,v in b.items(): r.add(k,s*v)
    return r
def deriv(rule,odd_names,x):
    """odd left derivation given on generators"""
    r=S()
    for (e,o),c in x.items():
        for g,p in e:
            if g in rule:
                d=dict(e); d[g]-=1
                rest=S({(tuple(sorted((a,b) for a,b in d.items() if b)),o):c*p})
                r=plus(r,mul(rule[g],rest))
        for i,g in enumerate(o):
            if g in rule:
                a=S({(e,o[:i]):c*(-1)**i}); b=S({((),o[i+1:]):1})
                r=plus(r,mul(mul(a,rule[g]),b))
    return r
# generators: phi (unpaired), phib/eta, v/th (neutral), z/xi (z odd first), I/mI (charge 1), k/K (k odd, charge 1), and conjugates
odd={'eta','th','z1','z2','z3','mI','mIb','k','kb'}
G=lambda n: gen(n,n in odd)
phi=G('phi')
def sc(c,x): return S({k:c*v for k,v in x.items()})
Q={'phib':G('eta'),'eta':S(),'v':G('th'),'th':S(),
   'z1':G('xi1'),'z2':G('xi2'),'z3':G('xi3'),
   'I':G('mI'),'mI':mul(phi,G('I')),'Ib':G('mIb'),'mIb':sc(-1,mul(phi,G('Ib'))),
   'k':G('K'),'K':mul(phi,G('k')),'kb':G('Kb'),'Kb':sc(-1,mul(phi,G('kb')))}
K={'eta':G('phib'),'th':G('v'),'xi1':G('z1'),'xi2':G('z2'),'xi3':G('z3'),
   'mI':G('I'),'mIb':G('Ib'),'K':G('k'),'Kb':G('kb')}
paired=set(Q)|{'xi1','xi2','xi3'}
charge={'I':1,'mI':1,'k':1,'K':1,'Ib':-1,'mIb':-1,'kb':-1,'Kb':-1}
ghost={'phi':2,'phib':-2,'eta':-1,'th':1,'z1':-1,'z2':-1,'z3':-1,'mI':1,'mIb':1,'k':-1,'kb':-1}
names=sorted(paired|{'phi','F1','F2','F3'})
def rnd():
    r=S()
    while len(r)<12:
        w=[names[i] for i in rng.integers(0,len(names),rng.integers(1,6))]
        if sum(charge.get(a,0) for a in w): continue
        m=S({((),()):int(rng.integers(1,9))})
        for a in w: m=mul(m,G(a))
        r=plus(r,m)
    return r
good=True
for _ in range(60):
    x=rnd(); qx=deriv(Q,odd,x); good&= not deriv(Q,odd,qx)          # Q^2=0 on gauge invariants
    lhs=plus(deriv(Q,odd,deriv(K,odd,x)),deriv(K,odd,qx))
    N=S({k:v*(sum(p for g,p in k[0] if g in paired)+sum(g in paired for g in k[1])) for k,v in x.items()})
    good&= not plus(lhs,{k:v for k,v in N.items() if v},-1)
ok('Q^2=0 and {Q,K}=N on 60 random gauge-invariant polynomials',good)
def deg(q): return {sum(ghost.get(g,0)*p for g,p in e)+sum(ghost.get(g,0) for g in o) for e,o in q}
ok('Q raises X9-X10 rotation charge by one on every generator; F neutral, phi charge 2',
   all(deg(Q[g])<= {ghost.get(g,0)+1} for g in Q))
ok('measure neutral: lambda 4(+1)+eta(-1)+3 zeta(-1); mu 4(+1)+4(-1)',4-1-3==0)

# the D368 toy insertion phi*phib*F.F has no closed completion that keeps F.F on its own
FF=S()
for c in '123': FF=plus(FF,mul(G('F'+c),G('F'+c)))
toy=mul(mul(phi,G('phib')),FF)
ok('phi phibar F.F is not closed',bool(deriv(Q,odd,toy)))
Psi=S()
for c in '123': Psi=plus(Psi,mul(mul(mul(phi,G('phib')),G('F'+c)),G('z'+c)))
V=deriv(Q,odd,Psi)
bos={k:v for k,v in V.items() if not k[1]}
ok('its closed relative is phi phibar F.(D-F) + fermions, zero on the support',
   bos and all(any(g.startswith('xi') for g,_ in k[0]) for k in bos))

# weights: chi 1, D,F 2, w -1, lambda 3/2, mu -1/2, g 4: every term of the leading action has weight 0
w=dict(chi=1,D=2,w=-1,lam=1.5,mu=-.5,g=4)
ok('weights of SWY (2.26): mu has weight -1/2 (PROOF had +1/2)',
   2*w['chi']+2*w['w']==0 and 2*w['mu']+w['chi']==0 and w['mu']+w['w']+w['lam']==0 and 2*w['D']-w['g']==0 and w['D']+2*w['w']==0)
# F-only monomials F^a g^-m, m integer, of weight 2 need a odd: no rotation scalar
ok('no scalar F^a g^m of weight 2 with integer m; one appears if m may be half-integer (class A)',
   all(a%2 for a in range(20) for m in range(-9,9) if 2*a+4*m==2) and
   any(a%2==0 for a in range(20) for m2 in range(-18,18) if 2*a+2*m2==2))

# ---------- 2. the actual light multiplet
n=8; dim=256
sgn=np.zeros((dim,dim)); idx=np.zeros((dim,dim),int)
def swaps(a,b):
    a>>=1; s=0
    while a: s+=bin(a&b).count('1'); a>>=1
    return -1 if s&1 else 1
pairs_=[(a,b,a|b,swaps(a,b)) for a in range(dim) for b in range(dim) if a&b==0]
A_,B_,C_,S_=map(np.array,zip(*pairs_))
def gm(x,y): return np.bincount(C_,(x[A_]*y[B_]*S_).real,dim)+1j*np.bincount(C_,(x[A_]*y[B_]*S_).imag,dim)
def e(i): v=np.zeros(dim,complex); v[1<<i]=1; return v
L=lambda a,A: 4*a+A
sig=[np.array([[0,1],[1,0]],complex),np.array([[0,-1j],[1j,0]]),np.array([[1,0],[0,-1]],complex)]
eps=np.array([[0,1],[-1,0]],complex)
def asd(ch):   # complex self-dual parametrisation of the 6 of SU(4): chi^{AB}, chi_34 = conj chi_12 etc.
    a,b,c=ch[0]+1j*ch[1],ch[2]+1j*ch[3],ch[4]+1j*ch[5]
    M=np.zeros((4,4),complex)
    M[0,1]=a; M[2,3]=np.conj(a); M[0,2]=b; M[3,1]=np.conj(b); M[0,3]=c; M[1,2]=np.conj(c)
    return M-M.T
lamlam={(i,j):gm(e(i),e(j)) for i in range(8) for j in range(8)}
def T(ch,xi):
    h=ch@ch; M=asd(ch); tot=np.zeros(dim,complex); one=np.zeros(dim,complex); one[0]=1
    s2=0
    for c in range(3):
        g=sig[c]@eps
        v=xi[c]*one
        for a,b in itertools.product(range(2),repeat=2):
            if g[a,b]:
                for A,B in itertools.product(range(4),repeat=2):
                    if M[A,B]: v=v+g[a,b]*M[A,B]*lamlam[L(a,A),L(b,B)]/h
        tot=tot+gm(v,v)
    d=h*h+tot[0]; x=-tot/d; x[0]=0
    r=one.copy(); p=one.copy()
    for _ in range(4): p=gm(p,x); r=r+p
    return h*h/d*r
def left(i,v):      # left derivative
    r=np.zeros(dim,complex)
    for m in range(dim):
        if m>>i&1: r[m^(1<<i)]+=v[m]*(-1)**bin(m&((1<<i)-1)).count('1')
    return r
ok('charge lattice: T has only even powers of lambda',np.allclose([T(rng.normal(size=6),rng.normal(size=3))[m] for m in range(dim) if bin(m).count('1')%2],0))
# find every linear odd charge lam d/dchi + xi d/dlam that kills T
rows=[]
for _ in range(3):
    ch=rng.normal(size=6); xi=rng.normal(size=3); t=T(ch,xi); d=1e-4
    dT=[(8*(T(ch+d*u,xi)-T(ch-d*u,xi))-(T(ch+2*d*u,xi)-T(ch-2*d*u,xi)))/(12*d) for u in np.eye(6)]
    cols=[gm(e(i),dT[a]) for i in range(8) for a in range(6)]+[xi[c]*left(i,t) for i in range(8) for c in range(3)]
    rows.append(np.array(cols).T)
M=np.concatenate(rows); u,s,vh=np.linalg.svd(M,full_matrices=False)
null=vh[s<1e-7*s[0]].conj()
print('   singular values around the gap',s[-10:].round(10)); ok('exactly eight charges annihilate T',len(null)==8)
# choose the charge with Q phi=0, phi=chi_12 (or its conjugate) and a rotation singlet: Q = eps^{aA}Q_{aA}, A=1,2
ph=np.array([1,1j,0,0,0,0]); phb=ph.conj()
def split(q): return q[:48].reshape(8,6),q[48:].reshape(8,3)
best=None
for p,pb in ((ph,phb),(phb,ph)):
    # charges killing p: linear conditions
    C=np.array([split(q)[0]@p for q in null]).T
    uu,ss,vv=np.linalg.svd(C); k=(vv[np.sum(ss>1e-6):]).conj()
    print('   charges killing this phi:',len(k)); 
    if len(k)==4: best=(p,pb,k)if best is None else best
p,pb,k=best
# twisted singlet: each lam shift direction (8x3) should map xi^c to three orthogonal lam's: choose generic member and test integral identity for all four
def rule():  # degree-5 rule on S^5
    n6=6; pts=[];w8=[]
    for i in range(6):
        for s1 in (1,-1): x=np.zeros(6); x[i]=s1; pts.append(x); w8.append((4-n6)/(2*n6*(n6+2)))
    for i,j in itertools.combinations(range(6),2):
        for s1 in (1,-1):
            for s2 in (1,-1): x=np.zeros(6); x[i]=s1/2**.5; x[j]=s2/2**.5; pts.append(x); w8.append(1/(n6*(n6+2)))
    return np.array(pts),np.array(w8)
P,Wt=rule(); ok('sphere rule normalised',abs(Wt.sum()-1)<1e-14)
gx,gw=np.polynomial.legendre.leggauss(60)
xi=np.array([.7,-.4,.5]); s0=np.linalg.norm(xi)
top=dim-1; F=rng.normal(size=3)
q=np.array([1,.3,-.7,.4])@k@null; lam_dchi,xi_dlam=split(q)
# zeta^c: odd linear functions with Q zeta^c = xi^c (dual to the shift directions)
Z=np.linalg.pinv(xi_dlam)                  # 3x8: zeta^c = Z[c,i] lam_i
ok('three lambda pair with D-F under one charge',np.allclose(Z@xi_dlam,np.eye(3)))
et=lam_dchi@pb                              # eta = Q phibar
ok('eta is Q-closed, eta nonzero',np.allclose(et@xi_dlam,0) and np.linalg.norm(et)>1e-3)
Fz=F@Z
def lin(v): return sum(v[i]*e(i) for i in range(8))
I=np.zeros(4,complex)
for x,wx in zip(gx,gw):
    a=(x+1)*np.pi/4; h=s0*np.tan(a); jac=np.pi/4*s0/np.cos(a)**2*wx
    for pt,wt in zip(P,Wt):
        ch=np.sqrt(h)*pt; t=T(ch,xi)
        f=(ch@p); fb=(ch@pb); m=np.pi**3*h*h/2*jac*wt
        I[0]+=m*t[top]                      # n=0
        I[1]+=m*h*t[top]                    # bare mass-type insertion
        I[2]+=m*f*fb*(F@xi)*t[top]          # bosonic part of V
        I[3]+=m*f*gm(gm(lin(et),lin(Fz)),t)[top]     # Q(phi phib zeta.F) = phi eta zeta.F + phi phib xi.F
print('   n=0, bare h, bosonic part, fermionic part:',I)
ok('n=0 integral vanishes away from D=F',abs(I[0])<1e-9*abs(I[1]))
ok('bare insertion h (not closed) is nonzero away from D=F',abs(I[1])>1e-3)
ok('toy-type insertion completed by its partner integrates to zero for D!=F',abs(I[2]+I[3])<1e-8*abs(I[2]) and abs(I[2])>1e-3)
print('ALL PASS')
