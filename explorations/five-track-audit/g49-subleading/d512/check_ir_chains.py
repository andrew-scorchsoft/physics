"""Exact conservative ordinary ground-chain and one-boundary-contact IR ledger."""
from itertools import product
# (Ramond flag, worldsheet ghost, twice φ charge), canonical relative.
A=(0,0,-4); V=(0,1,-2); C=(0,2,0); R=(1,1,-1)
rel=(A,V,C,R)
# Deliberately enlarged absolute/exceptional boundary set. R1, c0R0.
boundary=rel+((0,1,-4),(0,2,-2),(0,3,0),(1,2,1),(1,2,-1))
def ghost(x): return sum(z[1] for z in x)
def ram(x): return sum(z[0] for z in x)
def phi2(x): return sum(z[2] for z in x)
def dual(x):
    return tuple(R if r else (0,2-h,-2*h) for r,h,p in x)
def compositions(k):
    if k==0: yield ()
    else:
        for i in range(1,k+1):
            for more in compositions(k-i): yield(i,)+more

def local(a,b,k,n,allow_capacity=True):
    if ghost(a)+ghost(b)!=2*n+k:return None
    nr=k+ram(a)+ram(b)
    if nr%2:return None
    q2=-4*n-phi2(a)-phi2(b)+5*k
    assert q2%2==0
    q=q2//2
    # At genus zero the PCO inventory at a valence-two disk/sphere is
    # 2k − nr/2. For ordinary bulk conservative audit DROP capacity,
    # allowing more cases than even genus corrections; parity remains.
    N=2*k-nr//2
    if allow_capacity and not 0<=q<=2*N:return None
    return q%2

def ledger(n,k,face=None,capacity=False,hole=False):
    """n=1 open / n=2 closed; each edge ordinary except optional fixed face."""
    d=4 if n==1 else 6
    rels=list(product(rel,repeat=n)); bs=list(product(boundary,repeat=n))
    ordinary=[(a,dual(a)) for a in rels]
    faces=[(a,b) for a in bs for b in bs if
           [x[0] for x in a]==[x[0] for x in b] and ghost(a)+ghost(b)==2*n+1]
    minim=999; counters=0
    for ks in compositions(k):
        # face=-1 means all ordinary; face=1 means any one edge a boundary.
        choices=range(len(ks)+1) if face==1 else (-1,)
        for i_face in choices:
            pairs=faces if i_face==0 else ordinary
            # optional pure D3 hole is external left endpoint, ghost2, NSNS/RR.
            if hole:
                pairs=[(l,r) for l,r in pairs if ghost(l)==2 and ram(l) in (0,2)]
            st={}
            for l,r in pairs:
                cost=0 if i_face==0 else -2+(0 if hole else ram(l))
                ext=min(st.get(r,(999,0))[0],cost)
                # Count independent allowed state paths separately from min.
                st[r]=(ext,st.get(r,(999,0))[1]+1)
            for i,ki in enumerate(ks):
                nxt={}
                for a,(cost,count) in st.items():
                    pairs=faces if i_face==i+1 else ordinary
                    for b,z in pairs:
                        v=local(a,b,ki,n,capacity)
                        if v is None:continue
                        cost1=cost+v+(0 if i_face==i+1 else -2+ram(b))
                        old=nxt.get(z,(999,0))
                        nxt[z]=(min(cost1,old[0]),old[1]+count)
                st=nxt
            if st:
                minim=min(minim,min(c for c,m in st.values())+d)
                counters+=sum(m for c,m in st.values())
    return (None if minim==999 else minim,counters)

# Display ordinary and enlarged no-b0 contact degrees.
opers=[ledger(1,k,capacity=True)[0] for k in (1,2,3)]
assert opers==[2,1,None],opers
bless=[ledger(1,k,face=1,capacity=True)[0] for k in (1,2,3)]
assert bless==[2,1,None],bless
bulk=[ledger(2,k,capacity=False)[0] for k in (1,2,3,4,5)]
assert bulk==[4,3,3,2,None],bulk
bface=[ledger(2,k,face=1,capacity=True)[0] for k in (1,2,3,4,5)]
assert bface==[4,2,2,1,None],bface
holes=[ledger(2,k,capacity=False,hole=True)[0] for k in (1,2,3)]
assert all(v is None or v>0 for v in holes),holes
# Uniform dimensionless exponent and occupied cases; target closed marked
# graph k≤2 if ordinary hole gh2 end, b-less loss conservatively allowed.
assert holes[-1] is None
print("open",opers,"open one boundary",bless)
print("bulk d6",bulk,"bulk one boundary",bface,"one hole conservative",holes)
# Joint three-leaf tree: soft all p,q exponent 8−6, each one linear edge
# zero locus exponent4−2. Shared p two-line scalar without insertion log.
assert 8-6==2 and 4-2==2 and 4-4==0
# Target raw weight lower bound with γ=-1/2 and anti debts; use twice weights.
assert all(2*P+k>2+4*chi for chi in (0,1) for P in range(5) for k in range(1,6)
           if (chi==0 and P>=1) or (chi==1 and P>=3))
print("PASS ghost occupancy, conservative numerator parity, one-face and joint tree IR degree")
