# c and level matching on the other two named walls (a, b) of lift 21.
from t3 import *; from allsym import usable, closing
l=file21; G=group(*l); gens=[Lift(Mi,l[0]),Lift(Mj,l[1])]; M=Model(*l); cache={}
for nm,v in (('a',(1,-1,-1,1)),('b',(-1,1,1,1))):
    a=np.array([F(0)]*6+[F(t) for t in v],dtype=object); h=refl(a); comp=comp_of([h]); f=posvec(comp); p=closing(IdI,h,f,G,gens,cache)[0]
    r=analyse_pair(gens,G,*p,f,comp,M)[0]; ok=[D for D in r if D['level']]
    print(nm,'order',set(D['order'] for D in r),'pass',len(ok),'of',len(r),'c on scalars (all choices)',Counter(str(D['c on scalars']) for D in r),'strict c for passing:',set(D['c of a strict section'] for D in ok),flush=True)
