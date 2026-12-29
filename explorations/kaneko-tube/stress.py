"""Check the batch crossover and sensitivity to floating-point summation.
python stress.py /tmp/fast.so /tmp/tube.so [release_code_dir]
"""
import sys
import numpy as np
from simulate import solve, points
from validate import public

p = points(128,.03,131231)
assert len(p)>4096
a = solve(sys.argv[1],p,.03)
b = solve(sys.argv[2],p,.03,3)
np.testing.assert_array_equal(a,b)
for n in (2047,2048,2049,4095,4096,4097):
    np.testing.assert_array_equal(a[:n],solve(sys.argv[1],p[:n],.03,1))
print(len(p),'events, 18 fields, batch comparisons passed',flush=True)
if len(sys.argv)>3:
    z = public(sys.argv[3],p,.03)
    np.testing.assert_allclose(a[:,:2,:,0],z,rtol=2e-8,atol=2e-8)
    print('release max absolute difference',abs(a[:,:2,:,0]-z).max())
