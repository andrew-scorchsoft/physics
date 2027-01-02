"""Recheck of duality remark, bispinor rank, tensor two-point function, cutoff transform, absolute
comparison, next-order charge kernels, Planck-length counting.  Nonzero exit on failure."""
import sys, itertools, math
import numpy as np, sympy as sp, mpmath as mp
ok=True
def check(n,c,info=''):
    global ok; ok&=bool(c); print('PASS' if c else 'FAIL',n,info)

# --- A. duality of the fixture, vectors versus covectors
eta=np.diag([-1,1,1,1,1,1.]).astype(complex); e=np.eye(6,dtype=complex)
eps=np.zeros((6,)*6)
for p in itertools.permutations(range(6)):
    eps[p]=np.linalg.det(np.eye(6)[list(p)])           # eps_{012345}=+1
def wedge(a,b,c):
    T=np.zeros((6,6,6),complex)
    for p in itertools.permutations(range(3)):
        s=np.linalg.det(np.eye(3)[list(p)]); v=[a,b,c]
        T+=s*np.einsum('i,j,k->ijk',v[p[0]],v[p[1]],v[p[2]])
    return T
def star(H):  # lower in, lower out, output indices first
    Hu=np.einsum('abc,ai,bj,ck->ijk',H,eta,eta,eta)
    return np.einsum('mnpijk,ijk->mnp',eps,Hu)/6
def fixture(low):
    f=(lambda v:eta@v) if low else (lambda v:v)
    p1,p2,u=e[0]+e[1],e[0]-e[1],e[2]+1j*e[3]
    H1=wedge(f(p1),f(u),f(e[4]-1j*e[5]))/2**.5; H2=wedge(f(p2),f(u),f(e[4]+1j*e[5]))/2**.5
    up=lambda H:np.einsum('mab,ai,bj->mij',H,eta,eta)
    K=np.einsum('mij,nij->mn',H1,up(H2)); K=K+K.T
    return H1,H2,K,f(u)
H1,H2,K,u=fixture(True)
check('vectors lowered: both self-dual',np.allclose(star(H1),H1) and np.allclose(star(H2),H2))
check('K=-8uu, eps:K=-32',np.allclose(K,-8*np.outer(u,u)) and np.isclose((e[2]-1j*e[3])@K@(e[2]-1j*e[3]),-32))
h1,h2,k,_=fixture(False)
check('read as covectors: both anti-self-dual, same K',np.allclose(star(h1),-h1) and np.allclose(star(h2),-h2) and np.allclose(k,K))

# --- B. bispinor rank one, a^b ~ u
s=[np.array(m,complex) for m in ([[0,1],[1,0]],[[0,-1j],[1j,0]],[[1,0],[0,-1]])]; I2=np.eye(2)
kr=lambda *m:__import__('functools').reduce(np.kron,m)
G=[1j*kr(s[0],I2,I2),kr(s[1],I2,I2),kr(s[2],s[0],I2),kr(s[2],s[1],I2),kr(s[2],s[2],s[0]),kr(s[2],s[2],s[1])] # upper index
assert all(np.allclose(G[i]@G[j]+G[j]@G[i],2*eta[i,j]*np.eye(8)) for i in range(6) for j in range(6))
sl3=lambda H:sum(H[i,j,l]*G[i]@G[j]@G[l] for i in range(6) for j in range(6) for l in range(6))/6
S1,S2=sl3(H1),sl3(H2); U=sum(u[i]*G[i] for i in range(6))
g7=G[0]@G[1]@G[2]@G[3]@G[4]@G[5]
im=lambda M:np.linalg.svd(M)[0][:,0]
a,b=im(S1),im(S2); ch=(a.conj()@g7@a)
Pch=(np.eye(8)+g7/ch)/2 if abs(ch)>.5 else None
rk=lambda M:np.linalg.matrix_rank(M,tol=1e-9)
Ub=Pch@U
check('H1,H2 bispinors rank one',rk(S1)==1 and rk(S2)==1)
check('span(a,b)=image of chiral u-slash (rank 2)',rk(Ub)==2 and rk(np.column_stack([a,b]))==2 and rk(np.column_stack([Ub,a,b]))==2)

# --- C. chiral tensor, action (1/2)(Ht d5B - Ht Ht) of Perry-Schwarz (17): <Ht Ht> is polynomial/l6^2
k5=sp.Symbol('k5'); kk=sp.symbols('k0:5'); et=sp.diag(-1,1,1,1,1)
pairs=list(itertools.combinations(range(5),2))
# (Ht)^{mn}= (1/2) eps^{mnrst} d_r B_st ; eps^{01234}=-1 ; index positions: act on B_{st} (lower), output lowered
C=sp.zeros(10,10)
for I,(m,n) in enumerate(pairs):
    for J,(q,t) in enumerate(pairs):
        for r in range(5):
            if len({m,n,r,q,t})==5:
                sg=sp.LeviCivita(m,n,r,q,t)
                C[I,J]+=-sg*et[m,m]*et[n,n]*sp.I*kk[r]     # sum over s<t cancels the 1/2
k2=sum(et[i,i]*kk[i]**2 for i in range(5))
C3=(C*C*C).applyfunc(sp.expand)
lam=[sp.simplify(C3[i]/C[i]) for i in range(100) if C[i]!=0]
check('curl^3 = k^2 curl' ,all(sp.simplify(x-k2)==0 for x in lam) and all(C3[i]==0 for i in range(100) if C[i]==0),lam[0])
num=(C*(sp.I*k5*sp.eye(10)+C)).applyfunc(sp.expand)         # candidate numerator
# (i k5 - C) C (i k5 + C) = C(-k5^2 - C^2) = -C l6^2
res=((sp.I*k5*sp.eye(10)-C)*num).applyfunc(sp.expand)
pole=[sp.factor(sp.simplify(res[i]/C[i])) for i in range(100) if C[i]!=0]
print('   (i k5-C)C(i k5+C)=C*',pole[0])
check('tensor two-point numerator polynomial, single pole at l6^2=0',all(sp.expand(x+k5**2+k2)==0 for x in pole),pole[0])

# --- D. cutoff
xi,R=mp.mpf('2.3'),mp.mpf('7.1')
# m=R sin(th): smooth at the cutoff; finer panels near the log endpoint
num_=2*mp.pi*mp.quad(lambda h:R*mp.sin(h)*2*(mp.log(mp.cot(h/2))-mp.cos(h))*mp.besselj(0,xi*R*mp.sin(h))*R*mp.cos(h),
                     [mp.mpf(10)**-12,1e-4,1e-3,1e-2,.1,.3,.6,.9,1.2,mp.pi/2])
check('transform of G_R=2(atanh B-B)',abs(num_-4*mp.pi/xi**2*(1-mp.sin(R*xi)/(R*xi)))<1e-9,mp.nstr(num_,12))
y,V,S=mp.mpf('.7'),mp.mpf('.4'),None
thr=16*mp.pi**2*y/V
mn=min(4*mp.pi**2/(V*y)*abs(aa-bb*mp.mpc(xx,y))**2 for xx in (0,.3,.5) for aa in range(-4,5) for bb in (1,2))
check('lowest charged-row mass^2 >= 4pi^2 y/V, attained at x=0: threshold S V=16 pi^2 y',abs(4*mn-thr)<1e-12)
# row-by-row Poisson at small S V just above and below
def cut(Sv,k=1,N=400):
    tot=0
    for j in range(N):
        xx=mp.mpf(j)/N
        for bb in range(-6,7):
            if bb==0: continue
            for aa in range(-12,13):
                m2=4*mp.pi**2/(V*y)*abs(aa-bb*mp.mpc(xx,y))**2
                if 4*m2<Sv:
                    B=mp.sqrt(1-4*m2/Sv); tot+=2*(mp.atanh(B)-B)*mp.cos(2*mp.pi*k*xx)
    return tot/N
check('cut-off charge part zero below, nonzero above',cut(thr*mp.mpf('.999'))==0 and abs(cut(thr*mp.mpf('1.6')))>1e-4)

# --- E. absolute comparison from functional determinant, real scalar count explicit
s_,al,Y,T=sp.symbols('s alpha y T',positive=True)
# Gamma_E = (1/2)Tr log: cross term -(1/2) I ; I=(h:K) s^2/(1920 pi^2) sum(-log m^2); tree -(1/2)T h:K
ratio=(-sp.Rational(1,2)*30*s_**2/(1920*sp.pi**2))/(-sp.Rational(1,2)*T)
check('loop/tree',sp.simplify(ratio-s_**2/(64*sp.pi**2*T))==0)
T3=Y/((2*sp.pi)**3*al**2)
lin=ratio.subs(T,T3)*sp.pi*Y/3
check('linear-y: pi^2 alpha^2 s^2/24',sp.simplify(lin-sp.pi**2*al**2*s_**2/24)==0)
x_=sp.Symbol('x')
ser=sp.series(sp.gamma(1-2*x_)/sp.gamma(1-x_)**2,x_,0,3).removeO()
check('same as disc Gamma(1-2t)/Gamma(1-t)^2, t=alpha s/2',sp.simplify(ser.coeff(x_,2).rewrite(sp.pi)-sp.pi**2/6)==0)
sE=s_/sp.sqrt(Y); qk=sp.simplify(ratio.subs(T,T3)*2/(al*sE/2)**2)
check('charge k: pi sigma_-1 (alpha s_E/2)^2',sp.simplify(qk-sp.pi)==0,qk)
lg=sp.simplify(ratio.subs(T,T3)*(-1)/(al*sE/2)**2)
check('-log y term also equals -(pi/2) log y of f_1',sp.simplify(lg+sp.pi/2)==0,lg)
# Kronecker: numerical sum with heat-kernel zeta regularisation
def zreg(yy,xx):   # sum' -log(|a-b tau|^2/y) = Z'(0), Z(s)=sum' (y/|..|^2)^s
    tau=mp.mpc(xx,yy); N=12
    Q=[abs(aa-bb*tau)**2/yy for aa in range(-N*3,3*N+1) for bb in range(-N,N+1) if (aa,bb)!=(0,0)]
    # Z'(0)= sum' [Gamma(0,pi Q)] + sum' e^{-pi Q}/(pi Q) - 1 - (gamma+log pi) ... (self-dual theta)
    return sum(mp.e1(mp.pi*q)+mp.exp(-mp.pi*q)/(mp.pi*q) for q in Q if q<14)-1-mp.euler-mp.log(mp.pi)
def kron(yy,xx): return -mp.log(yy*abs(mp.qp(mp.exp(2j*mp.pi*mp.mpc(xx,yy)))*mp.exp(2j*mp.pi*mp.mpc(xx,yy)/24))**4)-2*mp.log(2*mp.pi)
check('Kronecker limit formula',abs(zreg(mp.mpf('.8'),mp.mpf('.3'))-kron(mp.mpf('.8'),mp.mpf('.3')))<1e-9,zreg(mp.mpf('.8'),mp.mpf('.3')))

# --- F. 1/m^2 charge kernel directly, by row-wise Fourier transform (no Schwinger)
yy,VV,kq=mp.mpf('.6'),mp.mpf('1.7'),6
tot=0
for d in (1,2,3,6):
    bb=kq//d
    # int dx over R of V y/(4pi^2) /((b x)^2+(b y)^2) e^{2 pi i k x}, two signs, per unfolding of a (b classes)
    f=lambda t:VV*yy/(4*mp.pi**2)/(bb*bb*(t*t+yy*yy))
    tot+=2*bb*2*mp.quadosc(lambda t:f(t)*mp.cos(2*mp.pi*kq*t),[0,mp.inf],omega=2*mp.pi*kq)
sig=mp.mpf(1)+mp.mpf(1)/2+mp.mpf(1)/3+mp.mpf(1)/6
check('sum 1/m^2 kernel = V/(2pi) sigma_-1 e^{-2 pi k y}',abs(tot/(VV/(2*mp.pi)*sig*mp.exp(-2*mp.pi*kq*yy))-1)<1e-9)

# --- G. Planck-length counting
g,rho,ls=sp.symbols('g rho ls',positive=True)
Vg=(2*sp.pi)**2*g*ls**2/rho**2; lP=(g/rho*ls**3)**sp.Rational(1,3)
check('V_E/alpha=(V/lP^2)^{3/2}/(2pi)',sp.simplify(Vg/sp.sqrt(g)/ls**2-(Vg/lP**2)**sp.Rational(3,2)/(2*sp.pi))==0)
check('T5 V=T3',sp.simplify(Vg/((2*sp.pi)**5*lP**6)-1/((2*sp.pi)**3*g*ls**4))==0)
# relative L-loop term of the minimal theory: T3^-L s^n V^(n-2L) -> Einstein: V_E^(n-2L)
ve=lambda LL,nn:nn-2*LL          # exponent of V_E
check('minimal theory, order s^3: no loop order is area independent',all(ve(l,3)!=0 for l in range(1,9)) and ve(1,2)==0)
c=sp.simplify((g**sp.Rational(3,2)*ls**6)/(lP**9*Vg**sp.Rational(-3,2)))   # alpha'^3 s^3 y^{-3/2} versus lP^9 V^{-3/2}
check('the f_2 coefficient scales as lP^9 V^{-3/2}',not c.has(g) and not c.has(rho) and not c.has(ls),c)
# ratio limits
for kq_,lim in((1,4),(2,10*mp.sqrt(2)/3)):
    s2=sum(mp.mpf(1)/d**2 for d in range(1,kq_+1) if kq_%d==0); s1=sum(mp.mpf(1)/d for d in range(1,kq_+1) if kq_%d==0)
    yy=mp.mpf(4000); r=8*mp.sqrt(yy)*kq_*s2*mp.besselk(1,2*mp.pi*kq_*yy)*mp.exp(2*mp.pi*kq_*yy)/s1
    check('f2/f1 limit k=%d'%kq_,abs(r-lim)<1e-3)
sys.exit(0 if ok else 1)
