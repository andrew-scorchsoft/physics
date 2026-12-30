"""Check SWY Berezin sign against (3.3) and (3.10) by exterior multiplication."""
from pathlib import Path
import sys
sys.argv=sys.argv[:3]
exec(Path(__file__).with_name('source_matrix.py').read_text().split('with redirect_stdout')[0])
from itertools import combinations
def wedge(B,C):
    out={}
    for i,x in B.items():
        for k,y in C.items():
            if set(i)&set(k):continue
            sign=(-1)**sum(a>b for a in i for b in k)
            z=tuple(sorted(i+k))
            out[z]=out.get(z,zero)+x*y*sign
    return out
def terms(B):
    return {(a,b): B[a,b]-B[b,a] for a,b in combinations(range(8),2) if B[a,b]!=B[b,a]}
H={(c,a):terms(kron(-P[c]@E,Sig[a])) for c in range(3) for a in range(6)}
for c1,c2,c3,c4 in product(range(3),repeat=4):
    s=zero
    for a,b in product(range(6),repeat=2):
        f=wedge(wedge(H[c1,a],H[c2,b]),wedge(H[c3,a],H[c4,b]))
        s+=f.get(tuple(range(8)),zero)
    assert s==Z(3*2**9*(3*(c1==c2)*(c3==c4)+3*(c1==c4)*(c2==c3)-2*(c1==c3)*(c2==c4)),0)
print('all 81 theta orientations and values match Eq (3.10)')
# k=1, chi=0, arbitrary w. Each of 8 lambda rows must be used exactly once.
# In exp(-S_F): i lambda^d_A [bar w_d mu^A + w_d bar mu^A].
for w in [toZ([1,0]),toZ([2+3j,-4+1j])]:
    wb=-E@cc(w)
    f={():one}
    for s,A in product(range(2),range(4)):
        f=wedge(f,{(4*s+A,8+A):j*wb[s], (4*s+A,12+A):j*w[s]})
    assert f[tuple(range(16))]==norm(w)**4
    print('Eq (3.3), coefficient',f[tuple(range(16))])
print('all orientation tests passed')
