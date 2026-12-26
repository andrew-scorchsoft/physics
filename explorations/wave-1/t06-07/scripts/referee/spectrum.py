"""Exponents of static axisymmetric modes on the uncorrected throat: null vectors beyond gauge appear only at l-1 and l+1, twice each."""
import sys; sys.path.insert(0,'.')
from lin import *
np.set_printoptions(precision=5,suppress=True,linewidth=160)
for al in (0.7,):
  for l in (1,2,3):
    for g in range(-1,6):
        s=np.linalg.svd(M0(l,al,g,0),compute_uv=False); sg=np.linalg.svd(M0(l,al,g+.3,0),compute_uv=False)
        print(al,l,g,'nulls',(s<1e-9).sum(),'generic',(sg<1e-9).sum())
