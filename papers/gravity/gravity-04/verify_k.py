"""Second implementation using six exact rational forms. Checks the
cleared polynomial matrix before its principal minors are taken."""
import time
import all_k as src
from sympy import QQ
K = src.R.to_field()
b,m=K.gens
zero=b*0
def audit(e):
    tick=time.time()
    V=src.build(e,return_matrix=True)
    print('branch',e,'captured', time.time()-tick,flush=True)
    # Independent integral for the blackening function.
    d=1-QQ(3,200)*b**2
    cstar=QQ(20021,7928)+3-4*b+b**3
    fac=(b*b*d*cstar)
    f=1-sum(K(q)*b**(i+1)/(i+1) for (i,j),q in fac.numer.items())/K(fac.denom)
    assert f.diff(b)==-b*b*d*cstar
    v=f/d
    C=cstar+e*b**3*v
    S=QQ(3,25)/d+4*e*b**4
    ell=b*S/4
    u=-C.diff(b)
    def der(A):
        return A.diff(b)-ell*m*A.diff(m)
    P=b*b*S*C/2+2*b*u+2*C
    M=der(b*v*S)-b*b*v*S-der(P)
    D=m+b*C
    # E from low_k symbolic_identity with t^2=q u, k^2=mq, p p_b=S_b/2.
    E=S*(m+m/(8*D**2)*(-4*C*b**3*S*D+4*b*der(S)*v*D+b*b*m*S**2*v+2*b*b*S*v*u+2*m*S*v))
    coeff,exponents,r0=(src.TENTH,(1,2,4,8),30) if e else (src.ZERO,(1,2,3,5,8),67)
    A,B,R,J=([sum(K(QQ(co,10**8))*b**i for co,i in zip(seq,exponents)) for seq in coeff]+[zero])[:4]
    gain=1+m/r0
    scale=d**6*(d*D)**2*gain**4*(S*d)*(u*d**2)
    assert scale.denom.is_ground
    def compare(x,h,g):
        # Fix coordinates x,h,g, but differentiate r=beta/q at fixed k.
        r=b*u*h+D*g
        Fxi=((A*x+B*h)/gain+J*r/gain**2,(B*x+R*h)/gain,J*x/gain**2)
        energy=(M+E)*x*x+u*h*h+D*g*g+2*b*u*(der(u)/u+ell)*x*h-b*S*(v-b*C+m*S*v/(4*D))*x*g
        grad=(b*x+g/2,g-m*b*S*x/(2*D),der(r)+ell*r+(C*r+m*u*h+m*m*S*x/2)/D)
        corr=der(v*(x*Fxi[0]+h*Fxi[1]+r*Fxi[2]))
        for a,p,c in zip(grad,(S,u/m,1/m**2),Fxi):
            corr-=v*(2*a*c+c*c/p)
        X=(x,h,g)
        exact=(energy+corr)*scale
        assert exact.denom.is_ground
        observed=sum(K(V[i,j])*X[i]*X[j] for i in range(3) for j in range(3))
        assert exact==observed
        print('checked quadratic polynomial',X,'elapsed',time.time()-tick,flush=True)
    for xx in ((1,0,0),(0,1,0),(0,0,1),(1,1,0),(0,1,1),(1,0,1)):
        compare(*(K(c) for c in xx))
    assert all(V[i,j]==V[j,i] for i in range(3) for j in range(3))
    print('All polynomial identities verified for branch',e,flush=True)
if __name__=='__main__':
    for e in (0,QQ(1,10)):
        audit(e)
