"""Exact D310 null-vector algebra and finite positive heat-kernel test."""
import math
import sympy as sp
from scipy.integrate import quad
from scipy.special import ive

def exact():
    r,a,z,j2,N=sp.symbols("r a z j2 N", positive=True)
    P=4*a*a*r**3-4*a*r+8/r-4*a*r*z+2*z/r+j2*r
    Q=-6*a*r-6/r
    F=sp.exp(-a*r*r+z)
    # For G(r,z), ΔG=G_rr+2G_r/r+2zG_rz/r+J²G_zz
    G=r*F
    lap=sp.diff(G,r,2)+2/r*sp.diff(G,r)+2*z/r*sp.diff(G,r,z)+j2*sp.diff(G,z,2)
    assert sp.simplify(lap/F-P-Q)==0
    # radial coefficient at arbitrary even source order N
    PN=4*a*a*r**3-4*a*(N+1)*r+(N*N+3*N+8)/r
    QN=Q
    # Divide all moments by <1/r>
    subs=lambda c3,c1,c_1:sp.factor(c3*(N+4)*(N+2)/4+c1*(N+2)/2+c_1)
    assert sp.simplify(subs(4,-4*(N+1),N*N+3*N+8)-3*(N+4))==0
    assert sp.simplify(subs(0,-6,-6)+3*(N+4))==0
    assert subs(4,-4*N-10,(N+1)*(N+2))==0
    print("Exact Δ(rF) and arbitrary-N radial null identities passed")
    for NN in (0,2,4,8,16):
        print(f"N={NN}: P={3*(NN+4)} <1/r>, Q={-3*(NN+4)} <1/r>")

def kernel(R,r,s):
    if R<=0:return 0.0
    if r<=1e-16:return R/s**2*math.exp(-R/s)
    # noncentral chi-square radial transition (four real dimensions).
    # ive(1,x)=exp(-x)I1(x) avoids overflow.
    arg=2*math.sqrt(R*r)/s
    return math.sqrt(R/r)/s*math.exp(-(math.sqrt(R)-math.sqrt(r))**2/s)*ive(1,arg)

def finite_flow():
    a=0.7
    for eps in (0.13,0.003):
        for N in (0,4,8):
            def initial_mass(r):return r**(N+5)/(r+eps)**3*math.exp(-a*r*r)
            initial=quad(initial_mass,0,math.inf,epsabs=2e-10,epsrel=2e-10)[0]
            for s in (0.2,0.9):
                def pmass(R):
                    return quad(lambda r: initial_mass(r)*kernel(R,r,s),0,math.inf,epsabs=1e-9,epsrel=1e-9)[0]
                after=quad(pmass,0,math.inf,epsabs=1e-7,epsrel=1e-7)[0]
                rel=abs(after/initial-1)
                assert rel<2e-7
                print(f"eps={eps:g} N={N} s={s:g}: rel mass error={rel:.3g}")
    for r in (0.0,0.1,1,5):
        for s in (0.2,0.9):
            check=quad(lambda R:kernel(R,r,s),0,math.inf,epsabs=1e-10,epsrel=1e-10)[0]
            assert abs(check-1)<1e-9
    print("Finite positive regulated heat-flow tests passed")
if __name__=='__main__':
    exact()
    finite_flow()
