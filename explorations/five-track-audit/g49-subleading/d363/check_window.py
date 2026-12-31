from math import gamma
import numpy as np

for p, c in [(4/3,1.5), (2/3,1.5*2**(2/3))]:
    a = 1/(6*p)
    for t in [.025, .006, .002]:
        L = (t*c)**(-1/p)
        ref = gamma(1+1/p)*L
        modes = np.arange(1, int(L*40**(1/p))+1)
        lead = np.exp(-t*c*modes**p).sum()
        assert 0 < ref-lead < 1.000001
        assert abs(lead/ref-1) < 1.000001/ref
    assert abs(4/(3*p) - (1 if p>1 else 2)) < 1e-13
    assert abs(1/3-a*p-1/6)<1e-13
    print("Power",p,"heat coefficient",gamma(1+1/p)*c**(-1/p),"controlled label exponent",a)
