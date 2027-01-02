from coh import *
import coh
from resp import *
res=pickle.load(open('res.pkl','rb'))
one_={((),()):Fraction(1)}
# Z0: density of the constant 1 is obtained from O=-1
z0=response({((),()):Fraction(-1)},4)
print('Z0/sqrt(pi/2) orders',[str(x[1]) for x in z0]); assert [x[1] for x in z0]==[Fraction(1,2**n*factorial(n)) for n in range(5)]
zero=lambda r: all(x[0]==0 and x[1]==0 and not x[2] for x in r)
show=lambda r:[(str(a),str(b),{k:str(v) for k,v in d.items()}) for a,b,d in r]
for W2 in (4,8,12):
    C,D=res[W2]
    im=D[-1]; bad=0;nt=0
    for p in im:
        r=response(p); nt+=any(density(p).values())
        if not zero(r): bad+=1; print('  nonzero on exact',show(r))
    ker=kernel(D[0]); B=[p for s,p in C[0]]; K=[comb(v,B) for v in ker]
    nk=[response(p) for p in K]
    gen=[response(p) for p in B]
    print('W',W2/2,'images',len(im),'with nonzero integrand',nt,'nonzero response',bad,'| kernel',len(K),'nonzero',sum(not zero(r) for r in nk),
      '| all invariants',len(B),'nonzero',sum(not zero(r) for r in gen),'divergent',sum(any(x[2] for x in r) for r in gen))
F2=ac.dot(ac.F,ac.F)
print('S0',show(response(S))); print('F.dS0/dF',show(response(sc(-1,P['FI'])))); print('F2',show(response(F2))); print('g',show(response(V('g'))))
print('k d/dk', show(response(add(*[sc(co*P_,P[k]) for k,co,P_ in [('x2N',CO['x2N'],1),('sm',CO['sm'],1),('sn',CO['sn'],1),('sc',CO['sc'],1),('mn',CO['mn'],1)]]))))
print('N F^2 (not closed)',show(response(mul(ac.N,F2))))
C,D=res[12]; exc=[[(g,n) for g,n in zip(GR,s) if n] for (s,p),d in zip(C[-1],D[-1]) if not zero(response(d,4))]
assert exc==[[('c',1),('ws',1),('bs',1)]],exc
assert all(zero(response(d,4)) for W in (4,8) for d in res[W][1][-1])
