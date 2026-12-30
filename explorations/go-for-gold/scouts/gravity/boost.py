"""Peak luminosity of one pulse seen in a boosted Bondi frame.  F(u,n)=dE/(du dOmega).  u'=K(n)u, K=1/(g(1-v.n)), dOmega'=K^2 dOmega, F'=F/K^4.
So on the cut u'=0:  L'=int F K^-2 dOmega = g^2 int F (1-v.n)^2."""
import numpy as np
c,w=np.polynomial.legendre.leggauss(4000); u=np.linspace(-6,6,2401)
pat={'isotropic':np.full_like(c,1/(4*np.pi)),'face-on (2,2)':5/(64*np.pi)*(1+6*c**2+c**4)}
print({k:round((2*np.pi*w*p).sum(),6) for k,p in pat.items()})
for name,p in pat.items():
    for g in (1,2,10,30,100):
        v=np.sqrt(1-1/g**2); K=1/(g*(1-v*c)); up=np.linspace(-6,6,801)*1.0
        L=lambda x:(2*np.pi*w*p*K**-2*np.exp(-(x/K)**2)/np.sqrt(np.pi)).sum()  # Gaussian pulse of unit energy, L0(0)=1/sqrt(pi)
        grid=np.concatenate([-np.logspace(1.5,-6,3000),np.logspace(-6,1.5,3000)*1])*g*1.0
        vals=np.array([L(x) for x in grid]); E=np.trapezoid(vals,grid)
        print(f"{name:14s} gamma={g:4d} peak ratio={L(0)*np.sqrt(np.pi):12.3f}  gamma^2(1+v^2<c^2>)={g*g*(1+v*v*(2*np.pi*w*p*c*c).sum()):12.3f}  E'/gamma={E/g:.4f}")
print("GW150914-like peak 1e-3 of c^5/G passes c^5/G at gamma =",[round(float(np.sqrt(1000/(1+(2*np.pi*w*p*c*c).sum()))),1) for p in pat.values()])
# light fronts in empty flat space: principal curvatures k1,k2: theta=k1+k2, |sigma|=|k1-k2|/2 ; 2504.10802 eq.172 needs theta^2>=4(1+g^2)|sigma|^2
print("flat light front with curvature ratio b=k2/k1 breaks eq.172 for Immirzi g^2 >", {b:round(((1+b)/(1-b))**2-1,3) for b in (0,.1,.25,.5,.8)})
