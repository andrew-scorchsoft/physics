# own global AdS4 stars. ds2=-f e^{2 d} dt2 + dr2/f + r2 dO; action R+6-F2-4|DPhi|2-4m2|Phi|2 (real phi)
# EOM: with Phi=phi, A=A(r). rho terms. f=1+r^2-2m/r
import numpy as np, sys
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
