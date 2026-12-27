"""Why do the cocycle and the -1-sector representation test disagree on some 222a lifts?"""
import sys; sys.path.insert(0,'../orbifold'); sys.dont_write_bytecode=True
from class222a import *
from reptest import D_traces, honest
random.seed(3)
P=dict((t,(i,j)) for t,i,j in L2)
G0=Group(P[0]); Z=cycles(G0.tab); print('cycles',len(Z))
for t in (8,40):
    al=alpha(s2.L,G0,Group(P[t])); print(t,'closed',closed(G0.tab,al),[str(sum(c*al(*x) for x,c in z.items())%1) for z in Z if sum(c*al(*x) for x,c in z.items())%1])
n=s2.N; I=np.array([[int(a==b) for b in range(n)] for a in range(n)],dtype=object)
bad=0
for _ in range(12):
    t=random.choice(list(P)); U=El(s2.L,I,[F(random.randint(0,7),8) for _ in range(n)]); Ui=El(s2.L,I,[-x for x in U.a])
    i,j=[U*g*Ui for g in P[t]]; al=alpha(s2.L,Group(P[t]),Group([i,j])); bad+=any(sum(c*al(*x) for x,c in z.items())%1 for z in Z)
print('translation conjugates with non-zero relative class (should be 0):',bad)
for t in P:
    i,j=P[t]; print(t,'i^2 phase',[str(x) for x in (i*i).a],[(x,honest(x)) for x in D_traces(s2,i,j,box=2)],flush=True)
