# Small-theta (corner) regime: S(theta, sigma) - 2 = theta * K(sigma/sqrt(theta)) + o(theta)?
import numpy as np
from math import pi, sqrt
from scipy.special import erf
exec(open('ppt.py').read().split("q = 199")[0])
def Sdirect(q, s, o=(0.3,1.1)):
    j=np.arange(q); F=np.exp(2j*pi*np.outer(j,j)/q)/sqrt(q); zph=np.mod(-2*pi*j/q,2*pi)
    gx=fsm(2*pi*j/q+o[0],s); gz=(F*fsm(zph+o[1],s))@F.conj().T
    return (np.abs(np.linalg.eigvalsh(np.diag(gx)+gz)).sum()+np.abs(np.linalg.eigvalsh(np.diag(gx)-gz)).sum())/q
lams=np.array([0,0.1,0.2,0.3,0.4,0.5,0.6,0.7,0.8,1.0,1.2,1.5,2.0])
for q in (300,600):
    th=2*pi/q; row=[(Sdirect(q,l*sqrt(th))-2)/th for l in lams]
    print(q, np.round(row,4), flush=True)
