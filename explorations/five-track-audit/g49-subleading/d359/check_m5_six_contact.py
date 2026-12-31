from itertools import combinations, permutations
from fractions import Fraction as F
import random, sympy as s
from collections import defaultdict
rng=random.Random(4431)

def add(*ps):
    d=defaultdict(F)
    for p in ps:
        for m,c in p.items(): d[m]+=c
    return {m:c for m,c in d.items() if c}
def scale(p,c):return {m:v*c for m,v in p.items() if v*c}
def cross(a,b):
    if a&b:return 0
    w=0
    while b:
        j=b&-b;b^=j
        w+=(a>>j.bit_length()).bit_count()
    return (-1)**w
def mul(a,b):
    d=defaultdict(F)
    for i,x in a.items():
        for j,y in b.items():
            if i&j==0:d[i|j]+=cross(i,j)*x*y
    return {m:c for m,c in d.items() if c}
def deriv(a,k):
    bit=1<<k
    return {m^bit:v*(-1)**((m&(bit-1)).bit_count()) for m,v in a.items() if m&bit}
def shift(a,n):return {m<<n:v for m,v in a.items()}
def Pmat(a,b):return a*b.T-b*a.T
def pf(P):return P[0,1]*P[2,3]-P[0,2]*P[1,3]+P[0,3]*P[1,2]
def eps(t):return (-1)**sum(a>b for i,a in enumerate(t) for b in t[i+1:])

def fixture(seed):
    rng=random.Random(seed)
    U=s.Matrix(4,6,[rng.randint(-2,2) for _ in range(24)])
    M=s.Matrix(6,6,[rng.randint(-2,2) for _ in range(36)])
    V=U*(M+M.T)
    L=s.Matrix.hstack(*[c for i in range(6) for c in(U[:,i],V[:,i])])
    P=[Pmat(L[:,2*i],L[:,2*i+1]) for i in range(6)]
    assert sum(P,s.zeros(4))==s.zeros(4)
    piv=L.rref()[1];N=[i for i in range(12) if i not in piv]
    R=L[:,list(piv)].inv()*L[:,N]; trans=[None]*12
    for i,j in enumerate(N):trans[j]={1<<i:F(1)}
    for i,j in enumerate(piv):trans[j]={1<<k:F(-R[i,k]) for k in range(8) if R[i,k]}
    Q=[[add(*[scale(trans[a],F(L[A,a])) for a in (2*i,2*i+1)]) for A in range(4)] for i in range(6)]
    z=[mul(trans[2*i],trans[2*i+1]) for i in range(6)]
    assert all(not add(*[x[A] for x in Q]) for A in range(4))
    return L,P,N,trans,Q,z

def build(seed):
    L,P,N,eta,Q,z=fixture(seed)
    ans={};anoms={};
    # B=(1/4)eps P Q Q; denominator pf(P_L).
    for Ls in combinations(range(6),3):
        if 0 not in Ls:continue
        p=sum((P[i] for i in Ls),s.zeros(4));den=pf(p)
        if not den:return False
        q=[add(*[Q[i][A] for i in Ls]) for A in range(4)]
        b=add(*[scale(mul(q[t[2]],q[t[3]]),F(eps(t)*p[t[0],t[1]],4)) for t in permutations(range(4)) if p[t[0],t[1]]])
        ans=add(ans,scale(mul(b,shift(b,8)),F(1,den)))
    contact=add(*[scale(mul(z[i],shift(z[j],8)),F(-pf(P[i]+P[j]))) for i in range(6) for j in range(6) if i!=j])
    total=add(ans,contact)
    errs=[]
    for I in (0,1):
        for A in range(4):
            d=add(*[scale(deriv(total,k+8*I), F((1 if a%2 else -1)*L[A,a^1])) for k,a in enumerate(N)])
            errs.append(len(d))
    print('seed',seed,'factor terms',len(ans),'contact terms',len(contact),'total coeffs',len(total),'Ward remainders',errs)
    assert not any(errs)
    # R-sym raising: same-I multiplication generators sum_i z_i^I;
    # mixed-I generator sum_i eps^{ab} eta_ia^1 eta_ib^2.
    R=[add(*z),shift(add(*z),8),add(*[add(mul(eta[2*i],shift(eta[2*i+1],8)),scale(mul(eta[2*i+1],shift(eta[2*i],8)),-1)) for i in range(6)])]
    re=[len(mul(r,total)) for r in R]
    print('R-raising remainder sizes',re)
    # SU2_R raising converts R2 eta to R1 eta (well-defined on quotient).
    re2=len(add(*[mul({1<<i:F(1)},deriv(total,8+i)) for i in range(8)]))
    print('SU2_R raising remainder',re2)
    return True

if __name__=='__main__':
    n=0
    for seed in range(4420,4450):
        if build(seed):n+=1
        if n==3:break
    assert n==3

# Verify all-B HSW(138) exchange numerator factor directly for each arm, for all
# 2^6 choices of little-group indices per R index. Because local correction has
# two same-R eta on one leg, it cannot contribute to a B component.
def check_hsw(seed):
    L,P,*_=fixture(seed)
    little=tuple([0,1])
    allbits=list(__import__('itertools').product(little,repeat=6))
    # δ4Q B_L coefficient for one selected eta per leg in canonical order.
    # determinants in the expression below carry full Grassmann wedge signs.
    def brace(cols): return L[:,list(cols)].det()
    def epscov(Lcols):
        return s.Matrix([brace([*Lcols,i]) for i in range(12)])
    count=0; errs=[]
    for subset in combinations(range(6),3):
        if 0 not in subset:continue
        if not pf(sum((P[i] for i in subset),s.zeros(4))):continue
        right=tuple(i for i in range(6) if i not in subset)
        ratios=set()
        # determinant sign of shuffling left then right is common to both R arms.
        split_sign=eps(subset+right)
        for ab in allbits:
            cols=[2*i+ab[i] for i in range(6)]
            c=s.Integer(0)
            for j,k in combinations(subset,2):
                rem=tuple(i for i in range(6) if i not in (j,k))
                bjk=sum(brace([2*i,2*i+1,cols[j],cols[k]]) for i in subset)
                c+=eps(rem+(j,k))*brace([cols[i] for i in rem])*bjk
            # HSW formula: sum internal constituent i of left triplet,
            # bracket left triple, i_a times bracket conjugate i^a, right triple.
            # Put spinor i first in second determinant (three swaps vs last).
            wL=[cols[i] for i in subset];wR=[cols[i] for i in right]
            h=sum(brace(wL+[2*i])*brace([2*i+1]+wR)-brace(wL+[2*i+1])*brace([2*i]+wR) for i in subset)
            # Sign from shuffle/choice of epsilon convention may flip but cancels between the two R arms.
            assert c==split_sign*h or c==-split_sign*h,(subset,ab,c,h)
            if h:ratios.add(c/h)
            count+=1
        assert len(ratios)==1, (subset,ratios)
    print('HSW all-B factor arm check',seed,count,'little-group selections; local completion gives zero on all-B')

if __name__=='__main__':check_hsw(4420)

# Prove generic injectivity of all-B component projections on the linear SUSY
# + R1<->R2-symmetric degree-(6,6) superamplitude space, independent of any
# assumption about local six-point supervertex classification.
def check_B_spans(seed):
    L,P,N,eta,Q,z=fixture(seed)
    D=s.Matrix(4,8,lambda A,j: (1 if N[j]%2 else -1)*L[A,N[j]^1])
    ns=D.nullspace();assert len(ns)==4
    # Invariant quotient linear forms. Lift to full original Grassmann variables
    # by assigning the nonpivot representatives only. δ4Q kills modifications by Q.
    forms=[{1<<orig:F(vec[k]) for k,orig in enumerate(N) if vec[k]} for vec in ns]
    forms_q=[{1<<k:F(vec[k]) for k in range(8) if vec[k]} for vec in ns]
    two_q=[mul(forms_q[i],forms_q[j]) for i,j in combinations(range(4),2)]
    DQ={0:F(1)}
    for A in range(4):DQ=mul(DQ,{1<<a:F(L[A,a]) for a in range(12) if L[A,a]})
    basis=[mul(DQ,mul(forms[i],forms[j])) for i,j in combinations(range(4),2)]
    # Coefficients for exactly one little-group eta per leg in one R index.
    from itertools import product,combinations_with_replacement
    cols=list(combinations_with_replacement(range(6),2))
    coef={ab:[poly.get(sum(1<<(2*i+a) for i,a in enumerate(ab)),F(0)) for poly in basis] for ab in product(range(2),repeat=6)}
    # Exact rank witness over prime modulus; rationals have invertible denominators.
    p=1000000007; piv={}; rank=0; chosen=[]
    def fp(x):return (x.numerator*pow(x.denominator,-1,p))%p
    def insert(row,label):
        nonlocal rank
        w=[fp(x) for x in row]
        for i,b in sorted(piv.items()):
            if w[i]: w=[(x-w[i]*y)%p for x,y in zip(w,b)]
        if any(w):
            j=next(i for i,x in enumerate(w) if x);inv=pow(w[j],-1,p);piv[j]=[(x*inv)%p for x in w];rank+=1;chosen.append((label,row))
    # R raising constraints on each symmetric degree-(2,2) basis element.
    R=[add(*z),shift(add(*z),8),add(*[add(mul(eta[2*i],shift(eta[2*i+1],8)),scale(mul(eta[2*i+1],shift(eta[2*i],8)),-1)) for i in range(6)])]
    sbasis=[add(mul(two_q[i],shift(two_q[j],8)),mul(two_q[j],shift(two_q[i],8))) if i!=j else mul(two_q[i],shift(two_q[j],8)) for i,j in cols]
    for k,r in enumerate(R):
        pp=[mul(r,b) for b in sbasis]
        for mask in sorted(set().union(*pp)):
            insert([a.get(mask,F(0)) for a in pp],(k,mask))
    Rrank=rank;assert Rrank==7,Rrank
    for pol in product(range(3),repeat=6): # 0=B00,1=B01,2=B11; sym indices for mixed.
        row=[F(0) for _ in cols]
        for ab in product(*[(0,1) if x==1 else (x//2,) for x in pol]):
            bb=tuple(x-a if x==1 else a for a,x in zip(ab,pol))
            r=coef[ab];t=coef[bb]
            for k,(i,j) in enumerate(cols):row[k]+=r[i]*t[j]+(r[j]*t[i] if i!=j else 0)
        insert(row,pol)
        if rank==21:break
    assert rank==21,(rank,seed)
    # Exact nonzero rational minor, not a probabilistic modular rank assertion.
    # Rank full mod p already certifies nonzero det over Q; independently verify.
    exact=s.Matrix([r for _,r in chosen]);det=exact.det(method='domain-ge') if hasattr(exact,'det') else 0
    assert det!=0
    print('R constraint rank',Rrank,'plus independent B projections',rank-Rrank,'=21; exact nonzero minor, denominator digits',len(str(det.q)))

if __name__=='__main__':check_B_spans(4420)
