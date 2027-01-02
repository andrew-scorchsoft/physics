"""Does the two-particle cut fix the s^2 log m^2 coefficient?  Off-shell one-loop test.

Every bubble is integrated exactly with its OFF-SHELL numerator (Schwinger/Wick in four dimensions),
never with its on-shell value.  For numerator N(l) of a bubble with Delta=m^2-s x(1-x):
  log part = int dx sum_n (-1)^n/(2^n n!) Delta^n <N_{2n}(q)> (-log Delta),  l=q-xP.
Terms without log are polynomials in (s,m^2), so they cannot carry m-dependence at s^2 or reach s^3/m^2.
Nonzero exit on failure.
"""
from sympy import *
from itertools import permutations
import sys
s,m2,x,w=symbols('s m2 x w',positive=True)
L=symbols('l0:4'); q=symbols('q0:4')
eta=diag(-1,1,1,1)
def dot(a,b): return sum(eta[i,i]*a[i]*b[i] for i in range(4))
P=[w,0,0,0]; p1=[w/2,w/2,0,0]; p2=[w/2,-w/2,0,0]
u=[0,0,1,I]; v=[0,0,1,-I]
LP=[-(L[i]+P[i]) for i in range(4)]           # second internal momentum, l+l'=-P
def dfact(n): return prod(range(1,2*n,2)) if n else 1
def wick(poly):                               # <q^a q^b> = eta^{ab}: independent components
    out={}
    for mon,c in Poly(poly,*q).terms():
        if any(k%2 for k in mon): continue
        n=sum(mon)//2; val=c
        for i,k in enumerate(mon): val*=eta[i,i]**(k//2)*dfact(k//2)
        out[n]=out.get(n,0)+val
    return out
def bubble(N):
    """returns (coefficient of -log m^2 as polynomial in s,m2 ; coefficient of s^3/m^2)"""
    N=expand(N)
    sub=expand(N.subs({L[i]:q[i]-x*P[i] for i in range(4)},simultaneous=True))
    W=wick(sub); D=m2-s*x*(1-x); pre=0
    for n,c in W.items(): pre+=Rational((-1)**n,2**n*factorial(n))*D**n*c
    pre=expand(expand(pre).subs(w,sqrt(s)))
    logc=expand(integrate(pre,(x,0,1)))
    # -log D = -log m2 + sum (s x(1-x)/m2)^j/j
    ser=sum((s*x*(1-x)/m2)**j/Integer(j) for j in range(1,7))
    full=expand(integrate(expand(pre*ser),(x,0,1)))
    return logc, full.coeff(s,3).coeff(m2,-1)
def s2(c): return Poly(c,s,m2).coeff_monomial(s**2)
ok=True
def check(name,cond,info=''):
    global ok; ok&=bool(cond); print('PASS' if cond else 'FAIL',name,info)

uv=dot(u,v)
lu,lv=dot(L,u),dot(L,v)
scal=2*lu**2*lv**2                            # <T_uu T_vv>, one real scalar, T=(d phi)^2
c0,c3=bubble(scal); base,base3=s2(c0),c3
print('one scalar: log coefficient',factor(c0),' s^3/m^2:',base3)
check('scalar normalisation: 2*(3 Wick pairings summing to 2(uv)^2)/4 * 1/2 * 1/30',base==2*2*uv**2*Rational(1,4)*Rational(1,2)*Rational(1,30),base)

# 1. on-shell-equivalent isotropic numerators
qperp2=(s/4-m2)                                # Q^2
iso=2*uv**2/4*Rational(8,15)*(s/4-m2)**2     # <(l_u l_v)^2>=uv^2/4*<q_perp^4>, <q_perp^4>=8/15 Q^4
ci,ci3=bubble(iso.subs(s,w**2))
check('isotropic on-shell form: same s^2 log',s2(ci)==base,(s2(ci),base))
check('isotropic on-shell form: same s^3/m^2',simplify(ci3-base3)==0,(ci3,base3))
print('   lower orders: tensor',c0,'| isotropic',ci)

# 2. Dirac loop: 2 massive Dirac = 8 states per (a,b); weights 12 and 20 expected from the sector table
sx=[Matrix([[0,1],[1,0]]),Matrix([[0,-I],[I,0]]),Matrix([[1,0],[0,-1]])]
Z=zeros(2); I2=eye(2)
def blk(a,b,c,d): return Matrix(BlockMatrix([[a,b],[c,d]]))
G=[blk(Z,I2,I2,Z)*I]+[blk(Z,-I*sx[i],I*sx[i],Z) for i in range(3)]   # {G,G}=2 eta (mostly plus)
for i in range(4):
    for j in range(4):
        assert simplify(G[i]*G[j]+G[j]*G[i]-2*eta[i,j]*eye(4))==zeros(4)
def sl(a): return sum((eta[i,i]*a[i]*G[i] for i in range(4)),zeros(4))
M=symbols('M')                                 # mass; M^2=m2
lmom=list(L); lq=[L[i]+P[i] for i in range(4)]
def dirac(V1,V2):
    t=(V1*(-I*sl(lmom)+M*eye(4))*V2*(-I*sl(lq)+M*eye(4))).trace()
    return expand(-expand(t)).subs(M,sqrt(m2))
# T_uu = psibar gamma_u d_u psi: vertex (I*l_u) gamma_u
Nf=2*dirac(sl(u)*I*lu, sl(v)*I*lv)
cf,cf3=bubble(Nf)
sgn=1 if s2(cf)/base>0 else -1
check('fermion loop s^2 log weight 12',sgn*s2(cf)/base==12,s2(cf)/base)
check('fermion loop s^3/m^2 weight 20',simplify(sgn*cf3/base3)==20,simplify(cf3/base3))

# 3. massive vector: F and m A correlators (no 1/m^2 survives), T_uu=F_ua F_u^a + m^2 A_u A_u
def FF(k,a,b,c,d):  # <F_ab F_cd> numerator, vectors a..d
    return dot(k,a)*dot(k,c)*dot(b,d)-dot(k,a)*dot(k,d)*dot(b,c)-dot(k,b)*dot(k,c)*dot(a,d)+dot(k,b)*dot(k,d)*dot(a,c)
def FA(k,a,b,c):    # m<F_ab A_c>, up to i
    return sqrt(m2)*(dot(k,a)*dot(b,c)-dot(k,b)*dot(a,c))
def AA(k,a,b): return m2*dot(a,b)+dot(k,a)*dot(k,b)
E=[[1 if i==j else 0 for i in range(4)] for j in range(4)]
def proca_TT():
    tot=0; k1=list(L); k2=[-(L[i]+P[i]) for i in range(4)]
    for a in range(4):
        for b in range(4):
            sg=eta[a,a]*eta[b,b]
            tot+=sg*2*FF(k1,u,E[a],v,E[b])*FF(k2,u,E[a],v,E[b])
    # F_ua (raised) contraction: T_uu=eta^{aa}F_ua F_ua, so <T T>=2 sum eta eta <FF><FF>
    for a in range(4):
        tot+=eta[a,a]*2*( I*FA(k1,u,E[a],v))*( I*FA(k2,u,E[a],v))        # F_ua..A_v both lines
        tot+=eta[a,a]*2*(-I*FA(k1,v,E[a],u))*(-I*FA(k2,v,E[a],u))
    tot+=2*AA(k1,u,v)*AA(k2,u,v)
    return expand(tot)
cv,cv3=bubble(proca_TT())
check('massive vector (Proca) s^2 log weight 13',s2(cv)/base==13,s2(cv)/base)
check('massive vector s^3/m^2 weight 45',simplify(cv3/base3)==45,simplify(cv3/base3))
tot=5+12+s2(cv)/base
check('off-shell total 30 and 70',tot==30 and simplify(5+20+cv3/base3)==70)

# 4. genuine DBI F^4 vertex with the external pair, against T_vv, massless: must give 12 scalars
def fs(p,e): return Matrix(4,4,lambda i,j:eta[i,i]*eta[j,j]*(p[i]*e[j]-p[j]*e[i]))  # lower indices
# 4d opposite-helicity pair with the same K: F1=p1^u, F2=p2^u
F1,F2=fs(p1,u),fs(p2,u); gi=eta
K4=(F1*gi*F2.T+F2*gi*F1.T)
Kll=expand((Matrix(L).T*K4*Matrix(L))[0])      # K_mn l^m l^n
scalK=2*Kll*lv**2
cK,_=bubble(scalK); 
check('F1,F2 have no Pfaffian/trace cross term',simplify((gi*F1*gi*F2).trace())==0)
def quartic(A,B):   # bilinear form of (1/8)[tr F^4-(1/4)(tr F^2)^2] in loop fields A,B with F1,F2 external
    X=[gi*F1,gi*F2,gi*A,gi*B]
    t4=0
    for p in permutations(range(1,4)):         # cyclic classes: 4 rotations x 6 orders
        t4+=4*(X[0]*X[p[0]]*X[p[1]]*X[p[2]]).trace()
    tt=lambda i,j:(X[i]*X[j]).trace()
    t22=8*(tt(0,1)*tt(2,3)+tt(0,2)*tt(1,3)+tt(0,3)*tt(1,2))
    return (t4-Rational(1,4)*t22)/8            # second derivative: field a and b each once
def bas(a,b):
    R=zeros(4); R[a,b]+=1; R[b,a]-=1; return R
pairs=[(a,b) for a in range(4) for b in range(a+1,4)]
Q={}
for i,pa in enumerate(pairs):
    for j,pb in enumerate(pairs):
        Q[i,j]=expand(quartic(bas(*pa),bas(*pb)))      # coefficient of f_i f_j' (both orders)
def TV(A,B): # T_vv bilinear second derivative of (1/2) F_va F_v^a
    va=Matrix(v); a=va.T*A; b=va.T*B
    return expand((a*gi*b.T)[0])
Tm={(i,j):TV(bas(*pa),bas(*pb)) for i,pa in enumerate(pairs) for j,pb in enumerate(pairs)}
k1=list(L); k2=[-(L[i]+P[i]) for i in range(4)]
def cor(k,i,j):
    a,b=pairs[i]; c,d=pairs[j]; kk=[eta[n,n]*k[n] for n in range(4)]
    return kk[a]*kk[c]*eta[b,d]-kk[a]*kk[d]*eta[b,c]-kk[b]*kk[c]*eta[a,d]+kk[b]*kk[d]*eta[a,c]
C1={(i,j):expand(cor(k1,i,j)) for i in range(6) for j in range(6)}
C2={(i,j):expand(cor(k2,i,j)) for i in range(6) for j in range(6)}
Nv=0
for (i,j),c in Q.items():
    if c==0: continue
    for (r,t),d in Tm.items():
        if d!=0: Nv+=c*d*C1[i,r]*C2[j,t]
cq,_=bubble(expand(Nv).subs(m2,0))
# scalar: vertex second derivatives (K l l')(l_v l'_v)
lK=-(Matrix(L).T*K4*Matrix(k2))[0]; Ns=expand(lK*(-dot(L,v)*dot(k2,v)))
cs,_=bubble(Ns)
top=lambda c:Poly(c,s,m2).coeff_monomial(s**3)   # K carries one factor of s
r=simplify(top(cq)/top(cs))
check('DBI F^4 vertex x T_vv, off shell: 12 real scalars',abs(r)==12,r)

# 5. counterexample: 1/m^2 numerators DO break the inference
bad=expand(uv**2*w**4*(dot(L,L)+m2)/m2)          # vanishes on shell, A has dimension 4 over m^2
cb,_=bubble(bad)
cb=expand(cb)
check('counterexample: cut-free numerator s^2(l^2+m^2)/m^2 shifts s^2 log m^2',cb.coeff(s,2)!=0,cb)
# and the polynomial ones never do
good=True
for A in (w**2,m2,dot(L,L),lu*lv,dot(L,P),dot(p1,L),dot(p2,L)*2,dot(LP,LP)):
    for D in (dot(L,L)+m2,dot(LP,LP)+m2):
        c,_c3=bubble(expand(A*D)); good&=(s2(c)==0 and _c3==0)
check('polynomial dimension-2 A,B: no s^2 log m^2 and no s^3/m^2',good)
# 6. the same count done on the total dimension (six), because p1,p2 inside H1,H2 may contract with l:
#    A,B then have total dimension four; eps:K carries one power of s, so the target is s^3 in total
good=True
for A in (dot(p1,L)*dot(p2,L),dot(p1,L)**2,w**4,w**2*m2,m2**2,w**2*dot(L,L),dot(L,P)*dot(p1,L),w**2*lu*lv,lu**2*lv**2):
    for D in (dot(L,L)+m2,dot(LP,LP)+m2):
        c,_c=bubble(expand(A*D)); good&=(Poly(c,s,m2).coeff_monomial(s**3)==0)
check('total dimension four A,B (including p1.l p2.l): no total s^3 log m^2',good)
sys.exit(0 if ok else 1)
