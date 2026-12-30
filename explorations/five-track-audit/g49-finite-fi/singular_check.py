"""Minimal remedy for the exact zero pivot failure in the diagnostic's fallback.
This tests an in-memory copy only. It does not cure near-singular roundoff."""
import sys
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).parent/'checks'))
import fast_trace_reduce as f
m=f.m
original=m.pf
code=Path(m.__file__).read_text()
code='def pf(M):'+code.split('def pf(M):')[1].split('def get(')[0]
assert code.count('        v *= d')==1
code=code.replace('        v *= d','        if d == 0: return 0j\n        v *= d')
scope={'np':np}
exec(code,scope)
m.pf=scope['pf']
x=np.zeros(44); x[36]=1
xx,sig,S,U=f.tmod.center(x)
out,flag=f.coefficients(xx,sig)
assert flag and np.array_equal(out,np.zeros(3))
print('U, S_min and corrected fallback',U,S,out)
rng=np.random.default_rng(23)
for _ in range(20):
    mat=m.linear(rng.normal(size=44))
    assert m.pf(mat)==original(mat)
print('20 generic matrices unchanged')
