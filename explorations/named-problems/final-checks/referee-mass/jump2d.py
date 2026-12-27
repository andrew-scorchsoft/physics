# Key step of Theorems 1 and 2: with one point z added, the part of E D_z phi that jumps over z dies when the
# two steps are boosted apart. 2D, count kernel U = a L_n(y) (bounded, does not decay exponentially). g solves g=Ubar+Ubar*g.
# Ubar = a J0(2 sqrt(yV)); g(tau)= a J0(mu tau), mu^2 = 2y - 2a. K1 = dUbar/dV.
import numpy as np
from scipy.special import jv
rng=np.random.default_rng(3)
y=1.0;a=-1.0; mu=np.sqrt(2*y-2*a)
g=lambda V:a*jv(0,mu*np.sqrt(2*V))
K1=lambda V:-a*np.sqrt(y/V)*jv(1,2*np.sqrt(y*V))
# light-cone coords: V=u*v. steps zeta=(l e^h, l e^-h),(l e^-h, l e^h), volume l^2
l=1.0;N=4*10**6
p=rng.random((N,2));q=rng.random((N,2))
print("h, energy; direct-stop term g*g ; jump term J ; sup_V sqrt(V)|K1|",)
for h in (0,1,2,3,4,5,6):
    z1=np.array([np.exp(h),np.exp(-h)])*l; z2=z1[::-1]
    P=p*z1; Qq=q*z2      # u=z-P in step 1, v=z+Q in step 2
    ku=lambda A,B:K1((A[...,0]+B[...,0])*(A[...,1]+B[...,1]))
    gu=g((z1-P).prod(1)); gv=g((z2-Qq).prod(1)); vol=l*l
    J=ku(z1,z2)+vol*(gu*ku(P,z2[None])).mean()+vol*(gv*ku(z1[None],Qq)).mean()+vol**2*(gu*gv*ku(P,Qq)).mean()
    print(h,round(np.cosh(h)*np.sqrt(2),1),round(g(vol)**2,5),f"{J:.5f}")
