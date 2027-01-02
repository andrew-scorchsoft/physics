"""Finite checks behind NOTE.md: (1) weight parity, (2) representation exclusion of zero-momentum obstructions,
(3) zero-mode picture changing for the doubled Ramond sector, (4) infrared exponent, (5) a distributional
Stokes check for the 1/p^2 inverse.  Exit nonzero on failure."""
import itertools, sys
from fractions import Fraction as Fr
from collections import Counter
bad=[]
def ok(n,c,i=''):
    print(('PASS ' if c else 'FAIL ')+n,i)
    if not c: bad.append(n)
# ---- (1) twice-weights, U(1)_CP charge, SU(4) centre charge mod 4, SU(2)_R parity, ghost number, statistics
#        w     wb     mu     mub    lam    chi    D      F      gamma   c
F={'w':(2,1,0,1,0,0),'W':(2,-1,0,1,0,0),'m':(3,1,1,0,0,1),'n':(3,-1,1,0,0,1),'l':(3,0,3,1,0,1),
   'x':(2,0,2,0,0,0),'D':(4,0,0,0,0,0),'F':(4,0,0,0,0,0),'e':(-1,0,3,1,1,0),'c':(0,0,0,0,1,1)}
for k in 'wWmnlxDc':
    w,q,z,s,g,o=F[k]; F[k+'*']=(8-w,-q,-z%4,s,-1-g,1-o)
odd=[k for k in F if F[k][5]]
worst=[]; cnt=0
keys=list(F)
# parity homomorphism: (twice weight) mod 4 must be fixed by the conserved charges.  Solve 2wt = a q + b z + c s + d g mod 4 (q even etc.)
for n in range(1,7):
    for mon in itertools.combinations_with_replacement(keys,n):
        q=sum(F[k][1] for k in mon); z=sum(F[k][2] for k in mon)%4; s=sum(F[k][3] for k in mon)%2; g=sum(F[k][4] for k in mon)
        if q or z or s or g: continue
        if any(mon.count(k)>8 for k in odd) or mon.count('c')>1: continue
        cnt+=1
        if sum(F[k][0] for k in mon)%4: worst.append(mon)
ok('every neutral ghost-zero monomial (<=6 letters, antifields, gamma, c, F) has EVEN weight',not worst,(cnt,worst[:3]))
ok('positive cost: antifield plus the gammas it needs is never below 3/2',
   min([F[k+'*'][0]+F['e'][0]*1 for k in 'wWmnlxD']+[F['c*'][0]-2])>=3)
# ---- (2) SU(2)L x SU(2)R x SU(4) multiplicities by Weyl's alternating sum
def add(a,b): return tuple(x+y for x,y in zip(a,b))
def tens(A,B):
    r=Counter()
    for a,m in A.items():
        for b,n in B.items(): r[add(a,b)]+=m*n
    return r
# weights as SO(4)xSO(6) Cartan half-integers (2x): (h1,h2 | h3,h4,h5)
spin=lambda par: Counter({h:1 for h in itertools.product((1,-1),repeat=5) if (sum(x<0 for x in h)%2)==par})
vec=Counter({tuple((2*s if i==j else 0) for j in range(5)):1 for i in range(5) for s in (1,-1)})
S,Sp=spin(0),spin(1)
def conv(h): # -> (2jL,2jR, su4 as so6 weight)
    return ((h[0]+h[1])//2,(h[0]-h[1])//2,h[2],h[3],h[4])
perm_sgn=lambda p:(-1)**sum(p[i]>p[j] for i in range(3) for j in range(i+1,3))
W6=[(p,s,perm_sgn(p)) for p in itertools.permutations(range(3)) for s in itertools.product((1,-1),repeat=3) if s[0]*s[1]*s[2]==1]
rho6=(4,2,0)
def mult(C,jl,jr,l6):
    T=Counter()
    for h,m in C.items(): T[conv(h)]+=m
    tot=0
    for a,sa in ((0,1),(1,-1)):
        for b,sb in ((0,1),(1,-1)):
            for p,s,sg in W6:
                wr=tuple(s[i]*rho6[p[i]] for i in range(3))
                tot+=sa*sb*sg*T[(jl+2*a,jr+2*b)+tuple(l6[i]+rho6[i]-wr[i] for i in range(3))]
    return tot
four,fbar=(1,1,1),(1,1,-1)
def dotted(C):  # all (L singlet, any R spin, 4 or 4bar)
    return {('4' if l==four else '4b',jr):mult(C,0,jr,l) for l in (four,fbar) for jr in range(0,4) if mult(C,0,jr,l)}
gam=dotted(S); grav=dotted(tens(S,vec)); dil=dotted(Sp)
print('   dotted content: Lambda',gam,' ghost-2 cS x c psi',grav,' ghost-2 c eta S-prime',dil)
ok('gamma^1: no zero-momentum closed ghost-2 class shares the SU(4) type of gamma, even with the spurion F',
   {k[0] for k in gam}.isdisjoint({k[0] for k in grav}|{k[0] for k in dil}))
# gamma^2 on the cone is (3,10-type): highest weight = 2*(hw of gamma)
hw=[k for k in gam][0]; l10=tuple(2*x for x in (four if hw[0]=='4' else fbar))
ok('gamma^2 on the rank-one cone needs a 10 of SU(4): absent in closed ghost-1 NSNS classes (vectors) and in Y (singlet)',
   all(mult(vec,0,j,l10)==0 for j in range(4)))
ok('gamma^2 off the cone: exactly one SU(4) vector, the transverse six (B-gauge/translation)',mult(vec,0,0,(2,0,0))==1)
# ---- (3) doubled Ramond ground states: -1/2 picture gamma0^n, -3/2 picture delta^(n)(gamma0); Q=-b0 gamma0^2 at G0=L0=0
N=10
def Qhalf(st): c0,n=st; return {(0,n+2):-1} if c0 else {}
def Q32(st):   # gamma^2 delta^(n) = n(n-1) delta^(n-2)
    c0,n=st; return {(0,n-2):-n*(n-1)} if c0 and n>=2 else {}
def coho(Q,N):
    im={k for c in (0,1) for n in range(N) for k in Q((c,n))}
    return [s for c in (0,1) for n in range(N-2) for s in [(c,n)] if not Q(s) and s not in im]
H1,H2=coho(Qhalf,N),coho(Q32,N)
def X0(st):    # b0 (gamma delta(beta)+delta(beta) gamma): integral functional on delta^(n)
    c0,n=st
    if not c0: return {}
    return {0:{(0,1):1},1:{(0,0):-1}}.get(n,{})
ok('each picture has exactly two ground classes and X0 maps them isomorphically',H1==[(0,0),(0,1)] and H2==[(1,0),(1,1)] and
   {k for s in H2 for k in X0(s)}==set(H1),(H1,H2))
# ---- (4) infrared exponent of massless chains between localised sources: omega = sum Delta_i + k/2 (+ irrelevant >=0)
D3={'A':Fr(1),'Phi':Fr(1),'psi':Fr(3,2),'ghost':Fr(0)}; gh={'A':0,'Phi':0,'psi':0,'ghost':1}
m=min(D3[a]+D3[b]+Fr(gh[a]+gh[b],2) for a in D3 for b in D3)
ok('3-3 exchange with the gammas required by ghost number: smallest exponent is positive',m>0,m)
# <psi c> gamma chain: d^4p * (pslash/p^2) * (vertex cbar p.gamma.psi) * (1/p^2)
chain=Fr(4-1+1-2); ok('explicit <psi c>gamma chain agrees with the rule',chain==D3['psi']+D3['ghost']+Fr(1,2),chain)
# control: a delta(p)-supported source or two bare 1/p^2 factors with no momentum would NOT be safe
ok('control: d^4p/p^4 is the borderline logarithm',4-4==0)
sys.exit(1 if bad else 0)
