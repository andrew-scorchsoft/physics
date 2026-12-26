"""How many six-field local terms are there for each pattern of tagged legs, and how many respect reflection?
Seeds: 6 SU(3) singlets (pairings) per pattern; evaluate all six components, my own code."""
from ref6 import *
import flint
def G(K,I,J): # component I of (all kept supercharges of one label) on eta_J
    a,b,c=J;o=[0]*6;o[a],o[b],o[c]=K.b[b][c],K.b[c][a],K.b[a][b];i,j,l=I
    return (o[i]*K.a[j][l]-o[j]*K.a[i][l]+o[l]*K.a[i][j])%P
def val(K,S,pi,rho):  # SU(3) singlet = sum over label assignments of the seed triples
    I=states(S,pi)[:3];J=states(S,rho)[:3]
    return sum(G(K,I[0],J[p[0]])*G(K,I[1],J[p[1]])%P*G(K,I[2],J[p[2]]) for p in itertools.permutations(range(3)))%P
# a superamplitude is a function on (S,pi); build all patterns at once and impose cyclicity / reflection by averaging seeds
SS=list(itertools.combinations(range(6),3))
def act(g,S,pi):
    I=states(S,pi);s=1;out=[]
    for J in I:
        m=[g[i] for i in J];s*=psign(m);out.append(tuple(sorted(m)))
    S2=out[3];Sc=[i for i in range(6) if i not in S2]
    # relabel kept labels so that S2[A] carries label A
    lab=[next(t for t in range(3) if S2[A] in out[t]) for A in range(3)];o=[out[t] for t in lab]
    pi2=tuple(next(t for t in range(3) if Sc[t] not in o[A]) for A in range(3));assert states(S2,pi2)==o+[S2]
    return S2,pi2,s
idx={(S,p):n for n,(S,p) in enumerate((S,p) for S in SS for p in PIS)}
cyc=[[(i+r)%6 for i in range(6)] for r in range(6)];ref=[[(r-i)%6 for i in range(6)] for r in range(6)]
def rk(rows):return flint.nmod_mat(len(rows),len(rows[0]),[v%P for r in rows for v in r],P).rank()
def total(group):
    seen=set();cl={}
    for key in idx:
        # signed orbit sum of the seed; vanish if some element maps it to minus itself
        orb={};bad=False
        for g in group:
            a=act(g,*key);k2=(a[0],a[1])
            if orb.setdefault(k2,a[2])!=a[2]:bad=True
        if not bad:cl[frozenset(orb)]=min(key[0] for key in orb)
    return len(cl)
if __name__=="__main__":
    for S in((0,1,2),(0,1,3),(0,1,4),(0,2,4)):
        rows=[]
        for _ in range(4):
            K=genkin();rows+=[[val(K,S,pi,rho) for rho in PIS] for pi in PIS]
        print('tagged legs',S,': independent terms',rk(rows))
    print('all patterns together: cyclic only',total(cyc),'; cyclic and reflection',total(cyc+ref))
