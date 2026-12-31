"""Raw all-six-fermion-bilinear even-spin numerator on a real genus-2 double.
Not the full open GSO prescription or BRST slice-completed amplitude.
"""
import itertools
import functools
import mpmath as mp
mp.mp.dps = 70
I=mp.j
branch=[mp.mpf(x) for x in (-3,-2,-1,1,2,3)]

def wgt(A,B):
    prod=mp.fprod((B[i]-B[j])**2 for i in range(3) for j in range(i+1,3))
    return prod*sum((A[i]-A[(i+1)%3])**4*(A[(i+1)%3]-A[(i+2)%3])*(A[(i+2)%3]-A[i])
                    *mp.fprod((A[i]-b)*(A[(i+1)%3]-b)*(A[(i+2)%3]-b)**2 for b in B)
                    for i in range(3))
parts=[]
for ii in itertools.combinations(range(6),3):
    if 0 not in ii:continue
    A=[branch[i] for i in ii]; B=[b for i,b in enumerate(branch) if i not in ii]
    w=wgt(A,B)
    assert w==wgt(B,A)
    parts.append((A,B,w))
assert len(parts)==10 and sum(w for _,_,w in parts)==0
Dbranch=mp.fprod((branch[i]-branch[j])**2 for i in range(6) for j in range(i+1,6))

# Both upper-plane positions are on the same half by analytic s(x)
# from positive infinity. Reflected points are the conjugate points.
z=[mp.mpf(4),mp.mpf(3)/2,
   mp.mpc('.2','.7'),mp.mpc('.2','-.7'),mp.mpc('2.5','.9'),mp.mpc('2.5','-.9')]
sp=lambda x,bb: mp.fprod(mp.sqrt(x-b) for b in bb)
def root_at(i,bb):
    if i in (3,5): return mp.conj(sp(z[i-1],bb))
    return sp(z[i],bb)
roots=[root_at(i,branch) for i in range(6)]

def kernel(A,B):
    sa=[root_at(i,A) for i in range(6)]
    sb=[roots[i]/sa[i] for i in range(6)]
    return [[(sa[i]*sb[j]+sb[i]*sa[j])/(2*(z[i]-z[j])) if i!=j else mp.mpc(0)
             for j in range(6)] for i in range(6)]
KS=[(kernel(A,B),w) for A,B,w in parts]

# All products are stripped by the universal prod s_i^-1 for each
# participating vertex, and by (det sigma)^2.
cyc=lambda K,idx:mp.fprod(K[i][j] for i,j in zip(idx,idx[1:]+idx[:1]))
for idx in [(0,1),(0,1,2)]:
    assert abs(sum(w*cyc(K,idx) for K,w in KS))/Dbranch < mp.mpf('1e-55')
# Four-cycle cross-check source (6.15): compare weight with nonsingular
# four-point determinant expression via arbitrary unnormalised omega:
# known relation is reported separately from raw sum; C4 must not vanish.
c4=sum(w*cyc(K,(0,1,2,3)) for K,w in KS)/Dbranch
assert abs(c4) > mp.mpf('1e-10')

def dot(a,b):return -a[0]*b[0]+sum(x*y for x,y in zip(a[1:],b[1:]))
v=lambda *x:tuple(map(mp.mpc,x))+(mp.mpc(0),)*(10-len(x))
k1=v(1,0,0,1);k2=v(1,0,0,-1)
k3=v(-mp.mpf('.5'),-mp.mpf('.5'),0,0);k4=v(-mp.mpf('.5'),mp.mpf('.5'),0,0)
mom=[k1,k2,k3,k3,k4,k4]
assert all(dot(k,k)==0 for k in mom)
assert all(sum(ki)==0 for ki in zip(*mom))
# Polarisation e=(u+i h v)/sqrt2, u x v=vec(k)/E.
rt=mp.sqrt(2)
sc=lambda a,c:tuple(x*c for x in a)
ep1=sc(v(0,1,I,0),1/rt);ep2=sc(v(0,1,-I,0),1/rt)
em3=sc(v(0,0,1,-I),1/rt)
es=[ep1,ep2,em3,em3]
u4=v(0,0,1,0);v4=v(0,0,0,-1)
ns=[u4,v4]+[tuple(mp.mpc(i==j) for i in range(10)) for j in range(4,10)]

def pfaff(A):
    @functools.lru_cache(None)
    def go(mask):
        if not mask:return mp.mpc(1)
        i=(mask&-mask).bit_length()-1
        tail=mask^(1<<i)
        out=mp.mpc(0)
        order=0
        while tail:
            j=(tail&-tail).bit_length()-1;tail^=1<<j
            if A[i][j]:
                out+=(-1)**order*A[i][j]*go(mask^(1<<i)^(1<<j))
            order+=1
        return out
    return go((1<<len(A))-1)

def numerator(polar):
    vv=list(itertools.chain.from_iterable(zip(mom,polar)))
    assert all(dot(k,e)==0 for k,e in zip(mom,polar))
    out=mp.mpc(0)
    for K,w in KS:
        M=[[dot(vv[i],vv[j])*K[i//2][j//2] for j in range(12)] for i in range(12)]
        out+=w*pfaff(M)
    return out/Dbranch/mp.fprod(roots)

rows=[numerator(es+[e,e])*(1 if i<2 else -1) for i,e in enumerate(ns)]
ns_sum=sum(rows)/mp.sqrt(8)
print('C4 stripped nonzero calibration:',mp.nstr(c4,25))
print('NSNS trace rows:', [mp.nstr(row,25) for row in rows])
print('NSNS full trace (bare all-bilinear):',mp.nstr(ns_sum,30))
# This test deliberately does not assume the answer.
if abs(ns_sum)>mp.mpf('1e-40'):
    print('NONZERO raw even-spin numerator, multiplies KN at order p^8.')
else:
    print('Raw all-bilinear sum vanishes on this slice to precision.')

# Independent I.18 + I.15 reconstruction of I.20. The table's sign
# choice corresponds to a labeling of the six odd characteristics, which
# can be found once by enumeration; the branch values are then irrelevant.
odd=[x for x in itertools.product((0,1),repeat=4)
     if (x[0]*x[2]+x[1]*x[3])%2]
def spair(x,y):return (-1)**((x[0]*y[2]+x[1]*y[3]-y[0]*x[2]-y[1]*x[3])%2)
allidx=tuple(range(6))
def th4(ii,us):
    ii=set(ii); jj=set(allidx)-ii
    if 0 not in ii:ii,jj=jj,ii
    sign=1 if 1 in ii else -1
    return sign*mp.fprod(us[i]-us[j] for subset in (ii,jj) for i,j in itertools.combinations(sorted(subset),2))
idxparts=[ii for ii in itertools.combinations(allidx,3) if 0 in ii]
def via_i18(ii,us,chars):
    jj=set(allidx)-set(ii)
    return th4(ii,us)*sum(spair(chars[i],chars[j])
          *mp.fprod(th4((i,j,b),us) for b in jj) for i,j in itertools.combinations(ii,2))
correct=[w for _,_,w in parts]
mapping=None
for chars in itertools.permutations(odd):
    vals=[via_i18(ii,branch,chars) for ii in idxparts]
    if vals==correct or vals==[-w for w in correct]:
        mapping=chars;signfix=1 if vals==correct else -1;break
assert mapping is not None
for us in ([mp.mpf(x) for x in (0,1,4,9,16,32)],
           [mp.mpc(x) for x in (1+2j,2-3j,4+1j,7-2j,11+3j,16-4j)]):
    for ii in idxparts:
        A=[us[i] for i in ii];B=[us[i] for i in allidx if i not in ii]
        assert signfix*via_i18(ii,us,mapping)==wgt(A,B)
print("Corrected factor agrees exactly with I.18 and signed Thomae table on 3 branch fixtures.")
print("I.18 sign relative corrected weight",signfix,mapping)
c4_ref=-((z[0]-z[1])*(z[2]-z[3])+(z[0]-z[3])*(z[2]-z[1]))/8; print("C4 reference",mp.nstr(c4_ref,25),"ratio",mp.nstr(c4/c4_ref,25)); assert abs(c4+c4_ref)<mp.mpf("1e-60") or abs(c4-c4_ref)<mp.mpf("1e-60")

# Evaluate genuine five-bilinear-one-current coefficient, with
# one reflected bulk3 factor chosen as the bosonic current and both
# bulk4 halves in fermion bilinears. The chiral current OPE with
# exp(i k_j X) supplies e_i·k_j times ∂_i ln E(i,j).
def five_current(i,j):
    ids=[q for q in range(6) if q!=i]
    out=mp.mpc(0)
    for ss,e in enumerate(ns):
        polar=es+[e,e]
        current=dot(polar[i],mom[j])
        vv=list(itertools.chain.from_iterable((mom[q],polar[q]) for q in ids))
        for K,w in KS:
            M=[[dot(vv[a],vv[b])*K[ids[a//2]][ids[b//2]] for b in range(10)] for a in range(10)]
            out+=w*pfaff(M)*current*(1 if ss<2 else -1)
    # I.18 sign calibrated by (6.15).
    return signfix*out/Dbranch/mp.fprod(roots[q] for q in ids)/mp.sqrt(8)
for i in (2,3):
    rr=[five_current(i,j) if j!=i else mp.mpc(0) for j in range(6)]
    print("five-bilinear current leg",i+1,"rows", [mp.nstr(x,25) for x in rr])
    assert abs(sum(rr))<mp.mpf('1e-55')
    assert abs(rr[0])>mp.mpf('1e-10')

# Independent check of every C5 and C3*C2 cycle formula used in the
# five-bilinear Pfaffian, DHS (6.16),(6.23). Strip det(sigma)^2,
# but not s_i factors, to align local coordinate differentials.
Delta=lambda i,j:(z[i]-z[j])/(roots[i]*roots[j])
Dquad=lambda i,j,k,l:Delta(i,k)*Delta(j,l)+Delta(i,l)*Delta(j,k)
def direct_cycle(*cycles):
    used=tuple(itertools.chain.from_iterable(cycles))
    val=sum(w*mp.fprod(cyc(K,seq) for seq in cycles) for K,w in KS)
    return signfix*val/Dbranch/mp.fprod(roots[q] for q in used)
def closed5(seq):
    out=mp.mpc(0)
    for q in range(5):
        i,j,k,l,m=seq[q:]+seq[:q]
        out-=(Dquad(j,l,k,m)+Dquad(i,l,k,m))/(16*(z[i]-z[j]))
    return out
def closed32(seq,pair):
    l,m=pair
    out=mp.mpc(0)
    for q in range(3):
        i,j,k=seq[q:]+seq[:q]
        out+=(Dquad(j,k,l,m)+Dquad(i,k,l,m))/(8*(z[i]-z[j]))
    return out
for ids in ((0,1,3,4,5),(0,1,2,4,5)):
    for perm in itertools.permutations(ids[1:]):
        seq=(ids[0],)+perm
        assert abs(direct_cycle(seq)-closed5(seq))<mp.mpf('1e-60')
    for triple in itertools.combinations(ids,3):
        pair=tuple(q for q in ids if q not in triple)
        assert abs(direct_cycle(triple,pair)-closed32(triple,pair))<mp.mpf('1e-60')
print("Independent direct-vs-DHS five-cycle and (3,2) cycle-product sums: 68 checks agree.")

# Symbolic proof of I.18 translation term-by-term, not just fixtures.
import sympy as S
us=S.symbols("u1:7")
def thsym(ii):
    ii=set(ii); jj=set(allidx)-ii
    if 0 not in ii:ii,jj=jj,ii
    sign=1 if 1 in ii else -1
    return sign*S.prod(us[i]-us[j] for subset in (ii,jj) for i,j in itertools.combinations(sorted(subset),2))
for ii in idxparts:
    jj=set(allidx)-set(ii)
    for i,j in itertools.combinations(ii,2):
        l=next(k for k in ii if k not in (i,j))
        lh=thsym(ii)*spair(mapping[i],mapping[j])*S.prod(thsym((i,j,b)) for b in jj)
        rh=(us[i]-us[j])**4*(us[j]-us[l])*(us[l]-us[i])*S.prod((us[b]-us[c])**2 for b,c in itertools.combinations(sorted(jj),2))*S.prod((us[i]-us[b])*(us[j]-us[b])*(us[l]-us[b])**2 for b in jj)
        assert S.cancel(lh/rh)==signfix
print("Signed Thomae symbolic translation: 30 terms agree, missing degree-six factor certified.")
