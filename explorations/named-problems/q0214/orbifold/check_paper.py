"""Known check: the Q8 T^6 example of arXiv:2612.19257 sec. 5 passes level matching but has anomaly 1/2 on S^3/Q8."""
from anomaly import *
n=8   # four circles at the self-dual radius, basis (k,w) per circle; left charge (k+w)/sqrt2
G=[[0]*n for _ in range(n)]
for a in range(4): G[2*a][2*a+1]=G[2*a+1][2*a]=1
L=Lat(G); I=np.array([[int(a==b) for b in range(n)] for a in range(n)],dtype=object)
sw=I.copy(); sw[:, [0,1,2,3,4,5,6,7]]=I[:, [2,3,0,1,6,7,4,5]]
def ph(v): return [F(x,4) for x in v for _ in (0,1)]   # v_L = sqrt2/4 (x) gives phase x(k+w)/4
one=El(L,I,[0]*n); 
import itertools
def rels(i,j): return i*i==j*j and i*(j*i)==j
i=El(L,I,ph([1,-1,1,-1])); j=El(L,sw,ph([1,1,1,1]))
print('closes on Q8:',rels(i,j),'order',Group([i,j]).n)
# reference with the same rotations and no shifts has i=1, so compare as homomorphisms of Q8
class Hom:
    def __init__(s,ref,gens):
        s.n=ref.n; s.tab=ref.tab; s.el=[]
        for w in ref.words:
            x=one
            for a in reversed(w): x=gens[a]*x
            s.el.append(x)
R=Group([i,j]); H0=Hom(R,[one,El(L,sw,[0]*n)]); H1=Hom(R,[i,j]); assert all(a==b for a,b in zip(H1.el,R.el))
al=alpha(L,H0,H1); print('closed',closed(R.tab,al))
Z=cycles(R.tab); print('anomaly values',sorted({sum(c*al(*x) for x,c in z.items())%1 for z in Z}))
# one copy only (X1,X2): the paper gets 1/4 on the generator
def sub(g,k): 
    a=g.a[:]; a[4:]=[F(0)]*4; return El(L,g.M,a)
i1,j1=sub(i,0),sub(j,0); print('half the shifts close:',rels(i1,j1)); H2=Hom(R,[i1,j1]); al=alpha(L,H0,H2)
print('anomaly values, one pair',sorted({sum(c*al(*x) for x,c in z.items())%1 for z in Z}))
