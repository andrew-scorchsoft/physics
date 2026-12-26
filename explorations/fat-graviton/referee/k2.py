from k2006 import pull,A,B,C
import numpy as np
from scipy.optimize import brentq
for s in (55,):
  for n,f in (("A",A),("B",B),("C",C)):
    w=pull(f(98),s,60*98); lam=brentq(lambda l:l**3*np.exp(-s/l)-w,5,300)
    print(n,"98 um at gap 55 equals an alpha=-1 Yukawa of range",round(lam,1),"; or alpha at 56um:",round(w/(56**3*np.exp(-55/56)),3))
