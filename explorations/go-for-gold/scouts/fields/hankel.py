"""Exact-arithmetic-style (mpmath, 200 digits) functional. For p(x)=1-c x+... of degree N, positivity int dmu p(b^2)^2>=0 gives
  P*E_N(c) + a0 - 8 c a1 >= -delta*A(0)*W ,  W = sum_{ij}|p_i p_j| (i+j)!^2 4^{i+j}/R^{i+j}  (Cauchy, |t|<=R=3.8)
(moments of b^{2n}: 4^n n!^2 * [t^n]A). Uses only Taylor data of A(t) at t=0. Prints smallest c excluding all (c3,d5)."""
import mpmath as mp, numpy as np, sys
from coeffs import F
from scipy.optimize import linprog
mp.mp.dps=400
def poly(N,c,mu=mp.mpf(0),R=mp.mpf('3.8')):
    f=[mp.factorial(n) for n in range(2*N+1)]
    G=lambda i,j: 4**(i+j)*f[i+j]**2                    # K0 moments
    reg=lambda i: mu*(f[2*i]*(4/R)**i)**2                # penalises large error norm
    M=mp.matrix(N-1,N-1);v=mp.matrix(N-1,1)
    for i in range(2,N+1):
        for j in range(2,N+1): M[i-2,j-2]=G(i,j)+(reg(i) if i==j else 0)
        v[i-2]=-(G(i,0)-c*G(i,1))
    sc=[1/mp.sqrt(M[i,i]) for i in range(N-1)]
    for i in range(N-1):
        v[i]*=sc[i]
        for j in range(N-1): M[i,j]*=sc[i]*sc[j]
    y=mp.cholesky_solve(M,v);p=[mp.mpf(1),-c]+[y[i]*sc[i] for i in range(N-1)]
    E=sum(p[i]*p[j]*G(i,j) for i in range(N+1) for j in range(N+1))
    W=sum(abs(p[i]*p[j])*f[i+j]**2*(4/R)**(i+j) for i in range(N+1) for j in range(N+1))
    return E,W
def worst(cons,hs=((0,0),(0,1),(1,1),(0,2))):
    """cons=list of (c,E,W). Smallest delta for which some (c3,d5) passes every constraint, all channels."""
    def okk(e,c3):
        l,u=-3.,3.
        for h in hs:
            C=F[h];b=C[0]+c3*C[1]+c3**2*C[2];d=C[3];n,m=b[0]+b[1],d[0]+d[1]
            L=[(b[0]*E+b[1]-8*c*b[2]+e*W*n,d[0]*E+d[1]-8*c*d[2]+e*W*m) for c,E,W in cons]+[(n,m)]
            for X,Y in L:
                if abs(Y)<1e-14:
                    if X<0:return False
                elif Y>0:l=max(l,-X/Y)
                else:u=min(u,-X/Y)
        return l<=u
    cs=np.linspace(-.6,1,801); lo,hi=-40.,0.
    a=[c for c in cs if okk(0.,c)]
    if a: return None,(min(a),max(a))
    at=None
    for _ in range(40):
        m=(lo+hi)/2; a=[c for c in cs if okk(10**m,c)]
        if a:hi=m;at=(min(a),max(a))
        else:lo=m
    return hi,at
if __name__=="__main__":
    cl=[0,.05,.1,.2,.35,.6,1,1.5,2.5,4]
    for N in map(int,sys.argv[1].split(',')):
        cons=[(c,)+tuple(map(float,poly(N,mp.mpf(c)))) for c in cl]
        print("N",N,"E:",["%.3g"%x[1] for x in cons],"log10W:",["%.1f"%np.log10(x[2]) for x in cons]);print("   -> log10 delta_min, c3 window:",worst(cons),flush=True)
