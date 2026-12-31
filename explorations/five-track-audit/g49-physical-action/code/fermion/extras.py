"""(1) exponents: no pole-free leading 4-fermion component; (2) mubar mu mubar mu with true 4-twist correlator;
(3) convention-free failure of printed action: fermion determinants at k=1,2; (4) colour-transposed reading."""
import itertools, numpy as np, collections, mpmath as mp
from fourfermion import *
import susycheck as S
cnt=collections.Counter()
FL=fields(1,1)
for pr in PROC:
    for t in itertools.product(*[[f for f in FL if f[0]==ch] for ch in pr]):
        L=[op(f) for f in t]
        if add(*L)==(0,0,0,0,0,-2,0): cnt[(pr,int(dot(L[0],L[1])),int(dot(L[1],L[2])),int(dot(L[0],L[2])))]+=1
print("(1) (process,n_12,n_23,n_13):count"); [print("   ",k,v) for k,v in sorted(cnt.items())]
print("    any (0,0,-2)?",any(k[1]==0 and k[2]==0 for k in cnt))
# (2) component eps_{ABCD}: x^{-1}(1-x)^{-1} (pi/2K(x))^2  ; K(m=x). s-end -> chi pole residue 1; t-end D3 continuum: 1/((1-x)log^2)
mp.mp.dps=20
f=lambda x: (mp.pi/2/mp.ellipk(x))**2/(x*(1-x))-1/x
a=mp.quad(f,[0,.5,.9,.99,.999]); 
# tail: K = K'(…): substitute q-variable; tau=K(1-x)/K(x): dx/(x(1-x)) = -pi^2/(4K(x)^2)... d(tau)  => integrand (pi/2K)^2 dx/(x(1-x)) = d(pi K'/K)*(-1)
y=lambda x: mp.pi*mp.ellipk(1-x)/mp.ellipk(x)
print("(2) check identity: integral[.2,.7]",mp.quad(lambda x:(mp.pi/2/mp.ellipk(x))**2/(x*(1-x)),[.2,.7]),"= y(.2)-y(.7) =",y(.2)-y(.7))
print("    hence int_eps^1 = y(eps) = -log(eps/16) : finite part = log 16 =",mp.log(16),"; check y(1e-8)+log(1e-8) =",y(mp.mpf('1e-8'))+mp.log(mp.mpf('1e-8')))
# (3)
def ferm(c,b,k,sd):
    S.k=k; S.SH=dict(l=(2,4,k,k),t=(2,4,k,k),m=(4,1,k),b=(4,k,1)); S.NF=sum(int(np.prod(s)) for s in S.SH.values()); n=S.NF
    E=np.eye(n).astype(complex); U=[S.unpack(e) for e in E]
    N=np.array([[S.Sf(c,b,U[i],U[j],sd,1) for j in range(n)] for i in range(n)]); M=N-N.T
    # remove tr theta zero modes
    off=8*k*k; T=np.eye(n); 
    Q=[]
    for i in range(n):
        if off<=i<2*off:
            r=(i-off)%(k*k)
            if r==k*k-1: continue
            v=T[i].copy(); 
            if r%(k+1)==0: v[i-r+k*k-1]=-1
            Q.append(v)
        else: Q.append(T[i])
    Q=np.array(Q); return np.linalg.slogdet(Q@M@Q.T)
rng=np.random.default_rng(7)
D1=dict(SWY,m=2); D2=dict(SWY,ll=-1j,tt=-1j,a=-1j)
print("(3) det of fermion form, tr(theta) removed: ratios to 'printed with c_m=+2'")
for k in (1,2):
    for tr in range(3):
        S.k=k; b=S.rb()
        r=[ferm(c,b,k,-1) for c in (D1,D2,SWY)]
        g=[x[0]*np.exp(x[1]-r[0][1])/r[0][0] for x in r]
        print("   k=%d config %d: rephased(Psi terms x i) %s   printed(4.11) %s"%(k,tr,np.round(g[1],6),np.round(g[2],6)))
# (4) printed formulas read with W_i^j as row i (w a column): slots b<-mu, m<-mubar, v<-w, w<- -wbar
S.k=2; S.SH=dict(l=(2,4,2,2),t=(2,4,2,2),m=(4,1,2),b=(4,2,1)); S.NF=80
print("(4) column reading; need I2*kappa=+2C again (natural kappa'=-kappa, c1'=-c2, c2'=c1)")
for cm in(2,-2,2j,-2j):
    for kap in(1,-1):
        c=dict(SWY,m=cm); c['1'],c['2']=-SWY['2'],SWY['1']
        s,_=S.nulls(c,-kap,sd=-1); print("   printed-form c_m=%s kappa=%+d : smallest sv %.1e"%(cm,kap,s[-1]))
