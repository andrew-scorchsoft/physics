# central Kretschmann etc along the toy branch
from toy import *
import sys
De,q=8.,8.; m2=40.
for p,A0 in ((.1,1.005875),(.2,1.025627),(.3,1.0666),(.4,1.1448),(.44,None),(.5,1.2972)):
    if A0 is None: A0=1.1938
    X=q*q*A0*A0*p*p; # centre: isotropic: R_ab+3g=4X dt dt/(..)+2m2 g phi^2
    Rtt=-(-3+2*m2*p*p)+4*X; Rii=(-3+2*m2*p*p)   # orthonormal R_tt, R_ii
    # static spherical centre: Riem: R_0i0i = Rtt/3 ; R_ijij = (Rii + Rtt/3... )/2
    a=Rtt/3; b=(Rii+a)/2; K=4*3*a*a+4*3*b*b; print(p,'K centre %.5g'%K)
