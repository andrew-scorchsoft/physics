from small import *
import itertools
Z=[(1,2),(1,3),(1,4),(2,3),(3,4),(2,4)]
def orbit(D):
    """all (S,pi) that are images of Z1 (cyclic, reflection, relabelling of kept labels) with label D as tag"""
    out=set();kept=[a for a in(1,2,3,4) if a!=D]
    for r in range(6):
        for refl in(0,1):
            seq=[Z[(r+i)%6] for i in range(6)]
            if refl:seq=seq[::-1]
            S=tuple(i for i in range(6) if D in seq[i])
            for pm in itertools.permutations(kept):
                # label A=0..2 <- pm[A]
                try:
                    s=[next(i for i in S if pm[A] in seq[i]) for A in range(3)]
                except StopIteration:continue
                if tuple(s)!=S:continue
                Sc=[i for i in range(6) if i not in S]
                pi=tuple(next(t for t in range(3) if pm[A] not in seq[Sc[t]]) for A in range(3))
                out.add((S,pi))
    return out
if __name__=="__main__":
    for D in(1,2,3,4):
        o=orbit(D);S=sorted(set(s for s,_ in o));print('drop',D,{s:[p for q,p in o if q==s] for s in S})
