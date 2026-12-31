"""Exact graph-count identities and lower skeleton valence checks."""
import itertools
import sympy as s
B,S,O,C=s.symbols("B S O C",integer=True,nonnegative=True)
L=O+C-B-S+1
T=C-S
assert s.expand((2+O+2*C-B-2*S)-(1+L+T))==0
assert s.expand(4+2*O+2*S-2*(O+C)+4*L+6*T-(4+4*(L+T)))==0
assert set((l,t) for l,t in itertools.product(range(3),repeat=2) if l+t==1)=={(0,1),(1,0)}
# Connected closed-edge component with a brane incidences, S internal sphere
# vertices deg>=3 and cycle count c. Edge count E=a+S-1+c.
# a>=1, T_component=c+a-1.
for a,n,c in itertools.product(range(1,8),range(8),range(4)):
    E=a+n-1+c
    feasible=(2*E>=a+3*n and E>=1)
    if feasible and c+a-1==0:
        raise AssertionError((a,n,c))
    if feasible and c+a-1==1 and c==0:
        assert (a,n,E)==(2,0,1)
# For pure-open connected 1-loop, E=V, sum(n_v-2)==4 for F=4.
options=[]
for V in range(1,5):
    for v in itertools.combinations_with_replacement(range(4,12,2),V):
        if sum(k-2 for k in v)==4:
            options.append(v)
assert options==[(6,),(4,4)]
R=s.Symbol("R",positive=True)
t=s.Symbol("t",positive=True)
assert s.integrate(t**-2,(t,R,s.oo))==1/R
assert s.integrate(t**-3,(t,R,s.oo))==1/(2*R**2)
print("coupling and homogeneous degree identities; closed-component and open-valence classification; heat tails pass")
