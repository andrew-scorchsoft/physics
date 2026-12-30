"""Verify the angular pilot tail witness by integer perfect matching recursion.
Only definitions from pinned newmc are used, with exact types in memory.
The integer scaling is sqrt(2) times its matrix. Use Gaussian integers coded as pairs.
"""
from pathlib import Path
import numpy as np
from functools import lru_cache
import hashlib,sympy as sy
src=Path(Path(__file__).resolve().parents[3] / 'papers/gravity/gravity-49/reviews/audit-v4/newmc.py').read_bytes()
assert hashlib.sha256(src).hexdigest()=='d2703ca78c5d32669fe6c4fc4f214390005bdaa446c8485de59a67f60062b11b'
s=src.decode().split('def quad')[0]
s=s[:s.index('assert all(')]+s[s.index('def split('):]
s=s.replace('np.eye(2)','np.eye(2,dtype=object)').replace('np.eye(4)','np.eye(4,dtype=object)').replace('72), complex','72), object').replace('np.sqrt(2)','root').replace('1j','unit')
ns={'root':sy.sqrt(2),'unit':sy.I}
exec(s,ns)
edges=[{} for _ in range(72)]
for k,vec in enumerate([{2:1,36:1,39:2},{14:1},{3:1,7:1}]):
    x=np.zeros(44,object)
    for i,v in vec.items():x[i]=v
    M=ns['linear'](x)
    M[56:,56:]=0
    for i,j in zip(*np.nonzero(M)):
        a,b=sy.expand(sy.sqrt(2)*M[i,j]).as_real_imag()
        assert a.is_Integer and b.is_Integer
        edges[int(i)].setdefault(int(j),[]).append((k,int(a),int(b)))
adj=[sum(1<<j for j in li) for li in edges]
def members(x):
    while x:
        j=x&-x
        yield j.bit_length()-1
        x-=j
@lru_cache(None)
def pf(mask):
    if not mask:return {0:(1,0)}
    i=min(members(mask),key=lambda a:(mask&adj[a]).bit_count())
    out={}
    for j in members(mask&adj[i]):
        # parity of surviving indices strictly between i,j, and Mij orientation
        h,l=sorted([i,j])
        sign=(-1)**((mask&((1<<l)-(2<<h))).bit_count()+(i>j))
        rest=pf(mask^(1<<i)^(1<<j))
        for k,a,b in edges[i][j]:
            for t,(c,d) in rest.items():
                r,s=out.get(k+t,(0,0))
                out[k+t]=r+sign*(a*c-b*d),s+sign*(a*d+b*c)
    return {k:v for k,v in out.items() if v!=(0,0)}
ans=pf(2**72-1)
print('Pf(sqrt(2) M) by degree, reduced fixture',dict(sorted(ans.items())))
assert ans[20][0]%97==91
print('t^20 coefficient in the real Pf(M)',sy.Rational(ans[20][0],2**18))
