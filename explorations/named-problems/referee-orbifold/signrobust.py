# sign must not change under conjugation by torus elements t in N-directions (changes all phases)
from operators import *
rng=np.random.default_rng(5); MT=lambda M:np.array(M.T.tolist(),dtype=object)
def conj(ai,aj):
    z=rng.integers(-3,4,10).astype(object); t=(np.eye(10,dtype=int).astype(object)-Mm.T).dot(z)*F(1,8)
    f=lambda M,a:[(x+y)%1 for x,y in zip(a,MT(M).dot(t)-t)]
    return f(Mi,ai),f(Mj,aj)
def test(name,ai,aj):
    b=conj(ai,aj); i=Lift(Mi,b[0]); j=Lift(Mj,b[1]); assert (i*i).same(j*j) and (i*j*i).same(j)
    T,res,s=run(*b); print(name,'conjugated: sign',np.round(s,6),'phases',{h:complex(np.round(c,4)) for h,c in res.items()},flush=True)
for n in (17,22): test(n,sols[n][:10],sols[n][10:])
for n,q in enumerate(ph_files()): test('file%d'%n,*q)
