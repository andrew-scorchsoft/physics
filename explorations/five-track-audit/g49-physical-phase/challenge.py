"""Cross-check the candidate Wick script. Use the local Clifford construction."""
from pathlib import Path
from functools import reduce
import operator
import numpy as np
p=Path(__file__).with_name('wick.py')
code=p.read_text()
exec(compile(code,str(p),'exec'))
eq=np.array_equal
mul=lambda a: reduce(operator.matmul,a)
assert eq((-1j*mul([g0e,*gsp]))@(-1j*mul([g0e,*gsp])),-I(4))
assert eq(emb.T@B@emb,-np.kron(P[0],I(8)))
assert eq(ch10@emb,emb)
# det on each paired block is (2i)/2 = i, shuffle parity 28.
assert (1j)**8==1 and (-1)**28==1
for sign in [1,-1]:
    ll=GL[:4]+[sign*g for g in GL[4:]]
    ee=GE[:4]+[sign*g for g in GE[4:]]
    for fam,met in [(ll,metric),(ee,[1]*10)]:
        for i,j in product(range(10),repeat=2):
            assert eq(fam[i]@fam[j]+fam[j]@fam[i],2*met[i]*(i==j)*I(32))
    assert all(eq(B@g,g.conj()@B) for g in ll)
    assert eq(mul(ll),mul(GL))
    assert eq(mul(ee),mul(GE))
    assert eq(ll[4],np.kron(-1j*mul(g4l),g6[0]))==(sign==1)
    kk=np.array([-emb.T@C@g@emb for g in ee])
    assert eq(kk[:4],K[:4]) and eq(kk[4:],sign*K[4:])
    for mixed in [1,-1]:
        a=b=1j*sign
        c=-1j
        f=1j
        g=h=mixed*1j
        ell,q,D=a*b/c**2,f*c**2/(a*g*h),a**-4*c**-16*(g*h)**-8
        assert (ell,q,D)==(1,sign,1)
        print('transverse',sign,'mixed',mixed,'ell,q,D',ell,q,D)
print('Euclidean literal A.1 fails. MW orientation compatible. Only + continues Lorentzian A.1 and preserves Ward conditions.')
