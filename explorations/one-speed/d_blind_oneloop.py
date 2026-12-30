"""One-loop top-speed shifts in 3+1 d Yukawa theory (Wilson fermion + scalar) on a
lattice with spatial spacing 1 and time spacing 1/xi. Tree-level speeds are both 1.
xi=1: isotropic path integral. xi->infinity: ordinary continuous-time Hamiltonian.
Prints delta(c^2)/g^2 for each species. Yukawa action: psibar(D+g phi)psi."""
import numpy as np
def run(xi,N,m=0.3,mu=0.3):
    Nt=int(round(N*xi))
    k=2*np.pi*(np.arange(N)+.5)/N
    k0=2*np.pi*(np.arange(Nt)+.5)/Nt      # = k_time/xi
    sx,cx=np.sin(k),np.cos(k)
    X=sx[:,None,None]; Y=sx[None,:,None]; Z=sx[None,None,:]
    s3=X**2+Y**2+Z**2
    w3=(1-cx)[:,None,None]+(1-cx)[None,:,None]+(1-cx)[None,None,:]
    Cx=cx[:,None,None]
    P=np.zeros(2); F=np.zeros(2)            # index 0 time, 1 space(x)
    for q in k0:
        s0=xi*np.sin(q); c0=np.cos(q); M=m+w3+xi*(1-c0)
        D=s0**2+s3+M**2; B=mu**2+2*w3+2*xi**2*(1-c0)
        for j,(sj,cj) in enumerate([(s0,c0),(X,Cx)]):
            dM=np.sin(q) if j==0 else X     # d/dk of the Wilson term
            dD=2*sj*cj+2*M*dM
            # sum_nu (d(s_nu/D))^2 - (d(M/D))^2
            a=cj**2/D**2-2*sj*cj*dD/D**3+(s0**2+s3)*dD**2/D**4
            b=(dM/D-M*dD/D**2)**2
            P[j]+=4*np.sum(a-b)
            F[j]+=np.sum(sj*(2*sj)/(B**2*D))
    vol=xi/(N**3*Nt)                        # int d^4k/(2pi)^4
    P*=vol; F*=vol
    return .5*(P[1]-P[0]), 2*(F[1]-F[0])
print("  xi   N   dc2_scalar/g^2   dc2_fermion/g^2   difference")
for xi in (1,1.5,2,4,8):
    for N in (24,40):
        a,b=run(xi,N); print(f"{xi:4} {N:4} {a:+.6f} {b:+.6f} {a-b:+.6f}")
