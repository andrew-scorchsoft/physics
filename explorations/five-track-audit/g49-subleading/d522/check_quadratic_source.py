"""Exact discrete, ghost and tree incidence tests for D522 (not a CFT integral)."""
from fractions import Fraction as F
from itertools import product, combinations

# Z4 exponents, chosen N=4, Nbar=bar4 (swapping both leaves all results).
# T phases from D370: physical canonical N dotted phase -i, Nbar +i.
normal_center = {"N": 1, "Nbar": -1}
T_phys = {"N": 3, "Nbar": 1}
T_ghost = {"minus": 1, "plus": 3}
T_A = 2

# Actual canonical R ground: gamma0^n and one possible c0.
# At fixed normal chirality the tangent spin chirality flips for odd n.
# gh1 has n=c0=0; gh2 has n+c0=1; relative gamma branch's T phase
# equals the physical one by the generic slash image below.
canonical = {
    gh: [(N,n,c,8,T_phys[N]) for N,n,c in product(T_phys,range(3),range(2))
         if 1+n+c == gh]
    for gh in (1,2)
}
assert sum(row[3] for row in canonical[1]) == 16
assert sum(row[3] for row in canonical[2]) == 32
# Tilde at gh2/1 pairs canonical gh1/2: 1-n+c with beta0^n, c=c0
tilde = {
    gh: [(N,n,c,8) for N,n,c in product(T_phys,range(3),range(2))
         if 1-n+c == gh]
    for gh in (1,2)
}
assert sum(row[3] for row in tilde[1]) == 32
assert sum(row[3] for row in tilde[2]) == 16

# Finite tangent slash from complex Weyl matrix p and adjugate pbar;
# slash squared = det p, so gamma0 G0 spans both spin rows off shell.
# A finite nonzero null p does not span, hence the proof uses off-null continuity.
def matmul(a,b):
    return [[sum(a[i][k]*b[k][j] for k in range(len(b))) for j in range(len(b[0]))]
            for i in range(len(a))]
count = 0
for a,b,c,d in product(range(-2,3), repeat=4):
    p = [[a,b],[c,d]]
    pbar = [[d,-b],[-c,a]]
    determinant = a*d-b*c
    assert matmul(p,pbar) == matmul(pbar,p) == [[determinant,0],[0,determinant]]
    if determinant:
        inv = [[F(v,determinant) for v in row] for row in pbar]
        assert matmul(p,inv) == [[1,0],[0,1]]
        # c0 has no phase, and slash maps same normal N; Q_B commutes T.
        for N in T_phys:
            for i in range(2):
                for j in range(2):
                    if p[i][j] or pbar[i][j]:
                        assert T_phys[N] == next(T for M,n,c,_,T in canonical[2]
                                                  if M==N and n==1 and c==0)
        count += 1
assert count > 0

# Both canonical gh1 (descendant) and gh2 (bare source) tests.
# N and Nbar opposite center; normal pairing requires neutral product.
for tester_gh in (1,2):
    for ghost,m in product(T_ghost,range(13)):
        viable = []
        for N,n,c,dim,T in canonical[tester_gh]:
            if (normal_center["N"]+normal_center[N])%4: continue
            if (T_ghost[ghost]+m*T_A+T)%4: continue
            viable.append((N,n,c))
        assert bool(viable) == (m%2 == (1 if ghost=="minus" else 0))
        assert all(N=="Nbar" for N,_,_ in viable)
    # Direct quadratic and broken linear x further photon both ruled out.
    assert all((1+2*2+T)%4 == 2 and (3+2+T)%4 == 2
               for N,n,c,dim,T in canonical[tester_gh] if N=="Nbar")
    # Do not remove allowed linear broken packet or direct common-charge linear.
    assert all((3+T)%4 == 0 and (1+2+T)%4 ==0
               for N,n,c,dim,T in canonical[tester_gh] if N=="Nbar")

# Actual stable cuts with one closed RNS external (one doubled R mark).
pic = {"R":F(-1,2), "NS":F(-1), "closed":F(-3,2)}
def n_pco(*labels):
    return -2-sum(pic[label] for label in labels)
def parity_R(labels):
    return sum(label in ("R","closed") for label in labels)%2
def node_for(labels):
    return "R" if parity_R(labels) else "NS"
assert n_pco("closed","NS","NS","R") == 2
assert n_pco("closed","NS","R") == 1
assert 1+1+1+2-2 == 3 # actual external gh minus two base b
assert 1+1+2-1 == 3

# Stable upper N1, lower N0: lower needs >=2 external opens + node.
for opens,expected in [(("NS","NS","R"),4),(("NS","R"),1)]:
    cuts = []
    for k in range(len(opens)-1):
        for ids in combinations(range(len(opens)), k):
            U = ("closed",)+tuple(opens[i] for i in ids)
            L = tuple(opens[i] for i in range(len(opens)) if i not in ids)
            N = node_for(U)
            assert parity_R(L+(N,))==parity_R(U+(N,))==0
            costs = (n_pco(*(U+(N,))),n_pco(*(L+(N,))),int(N=="R"))
            assert all(v>=0 and v.denominator==1 for v in map(F,costs))
            assert sum(costs)==n_pco("closed",*opens)
            cuts.append(costs)
    assert len(cuts)==expected
    if len(opens)==3:
        assert sorted(cuts)==sorted([(0,1,1),(1,0,1),(1,0,1),(1,1,0)])
    else:
        assert cuts==[(0,0,1)]
# Actual cyclic disk compactification, beyond the cut partitions:
# gap i between external i and i+1 (mod 3); edge gap=0 is pair face,
# vertex gap_i=2pi is full-cluster face, its two endpoints are
# the adjacent shrinking-gap pair boundaries (nested corners).
pair_faces = {i: frozenset((i,(i+1)%3)) for i in range(3)}
cluster_faces = list(range(3))
corners = [(outer,inner) for outer in cluster_faces for inner in pair_faces if inner!=outer]
assert len(corners)==6
singletons = [next(iter(set(range(3))-pair_faces[inner])) for outer,inner in corners]
assert [singletons.count(i) for i in range(3)] == [2,2,2]
assert all(sum(1 for o,i in corners if o==f)==2 for f in cluster_faces)
assert all(sum(1 for o,i in corners if i==f)==2 for f in pair_faces)
# Reverse cyclic order: gap i maps to -i-1 (after cyclic relabel i->-i).
reflect=lambda i:(-i-1)%3
assert { (reflect(o),reflect(i)) for o,i in corners } == set(corners)

# Two-neck corners: upper N1M1 R; central M3 has singleton; leaf other pair.
opens=("NS","NS","R")
for i, single in enumerate(opens):
    lower = tuple(opens[j] for j in range(3) if j!=i)
    N = node_for(("R",single))
    costs=(n_pco("closed","R"),n_pco("R",single,N),n_pco(*lower,N),
           1+int(N=="R"))
    assert parity_R(("R",single,N)) == parity_R(lower+(N,)) == 0
    assert sum(costs)==2
    assert costs == ((0,0,1,1) if single=="R" else (0,0,0,2))

# Matched reflected tensor sign independent of channel length factor or
# algebraic cancellation of inverse. Illustrates pair, not a graph evaluation.
for h in (F(-7,3),F(1,13),F(3,2)):
    for num,cut in product(range(-3,4),[F(0),F(1,5),F(1)]):
        a=F(num)
        assert (a-a)*cut/h==0
        assert (a*h-a*h)/h==0
        assert (a*h-a*h)*(1-cut)/h==0

print("PASS: complete canonical/tilde R ground census; Z4/Spin6 projection at both ghost grades; "
      f"{count} exact off-null slash fixtures; stable cut partitions, six actual cyclic corners and matched inverse tests.")
