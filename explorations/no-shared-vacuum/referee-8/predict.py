"""Random-matrix prediction (../quiet-vacuum/dyson.py) for the whole noise, with entry variance p for links and p^2 for exp(-V) on the same points, not p(1-p) for their difference."""
import sys,os
sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','quiet-vacuum'))
import dyson as d,numpy as np
from math import pi
from scipy.special import erf
def var(a):
    F=lambda s:np.sqrt(pi/(4*a*d.v))*erf(np.sqrt(a*d.v)*s)
    return lambda dt,r,R:(F(np.maximum(dt**2-(r-R)**2,0))-F(np.maximum(dt**2-(r+R)**2,0)))/(2*r*R)
for T in (11.12,15.72,22.24):
    o=[]
    for a in (1,2): d.var_ang=var(a); o.append(d.K*d.diamond(T)[0]/(8*pi))
    print(f"T={T}: noise floor/vacuum*sigma^4, links {o[0]:.4f}, averaged rule on the same points {o[1]:.4f}",flush=True)
