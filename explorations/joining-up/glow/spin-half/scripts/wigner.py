"""Wigner d functions d^J_{M,L}(theta), written out from the standard finite sum."""
import numpy as np
from math import factorial as fac
def dJ(J, M, L, th):
    if max(abs(M), abs(L)) > J: return 0*th
    c, s = np.cos(th/2), np.sin(th/2); o = 0*th
    for k in range(2*J+1):
        a = [J+L-k, k, M-L+k, J-M-k]
        if min(a) >= 0: o = o+(-1)**(M-L+k)*np.sqrt(fac(J+M)*fac(J-M)*fac(J+L)*fac(J-L))/np.prod([fac(i) for i in a])*c**(2*J+L-M-2*k)*s**(M-L+2*k)
    return o
