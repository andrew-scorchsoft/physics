"""Mean strength of the chain-corrected rules, for any expanding universe, from the profile along one light ray.
p_k = (chance that k random points of the thin interval are in order) / (its flat value) = I_k (2k+1)! / A^k,
where psi'' = lam a^4 psi, psi(0)=0, psi'(0)=1, psi(1) = sum lam^k I_k and A = 6 I_1.
strength / true = R * E[F],  R = a_x a_y / sqrt(A)."""
import numpy as np
from math import factorial
from scipy.integrate import quad
from scipy.optimize import brentq
B2={0:25/4,2:-21/4}                                             # exact to order (affine length)^2
B4={0:-2995/32,2:1953/8,3:-3465/16,4:2145/32}                   # exact to order (affine length)^4, unique
E4={0:1085/32,2:-567/8,3:-495/16,'22':2205/32}                  # same order, with p_2^2 in place of p_4
def I(a,K=6,N=2000):
    x,w=np.polynomial.legendre.leggauss(12); h=1/N
    t=((np.arange(N)[:,None]+(x+1)/2)*h).ravel(); W=np.tile(w*h/2,N); g=np.asarray(a(t))**4
    psi=t.copy(); out=[]
    # psi_{k}(t)=int_0^t (t-s) g psi_{k-1} ds
    for k in range(K):
        f=(g*psi).reshape(N,12)
        out.append(np.sum(W*(1-t)*g*psi))
        # nodal cumulative integrals by Legendre integration matrix
        J=IM(x)*h/2
        c0=np.concatenate([[0],np.cumsum((f*w*h/2).sum(1))])[:-1]; s=t.reshape(N,12)
        c1=np.concatenate([[0],np.cumsum((f*s*w*h/2).sum(1))])[:-1]
        F0=c0[:,None]+f@J.T; F1=c1[:,None]+(f*s)@J.T
        psi=(s*F0-F1).ravel()
    return np.array(out)
_im={}
def IM(x):
    if len(x) not in _im:
        V=np.polynomial.legendre.legvander(x,len(x)-1); n=len(x); P=np.zeros((n,n))
        for j in range(n):
            c=np.zeros(n); c[j]=1; q=np.polynomial.legendre.legint(c,lbnd=-1); P[:,j]=np.polynomial.legendre.legval(x,q)
        _im[len(x)]=P@np.linalg.inv(V)
    return _im[len(x)]
def p(a,K=6):
    i=I(a,K); A=6*i[0]; return {k:i[k-1]*factorial(2*k+1)/A**k for k in range(1,K+1)},float(a(np.array(0.))*a(np.array(1.))/np.sqrt(A))
def strength(a,B):
    q,R=p(a); q[0]=1; q['22']=q[2]**2; return R*sum(b*q[k] for k,b in B.items())
Om=.315;h0=67.4;Orad=2.4728e-5/(h0/100)**2*(1+.22710731766*3.046)
def lcdm(z,Or=Orad):
    """a(w) for w in [0,1] from redshift z (w=0) to now (w=1), w proportional to conformal time"""
    from scipy.integrate import solve_ivp
    H=lambda a:np.sqrt(Or+Om*a+(1-Om-Or)*a**4)      # a' in units of H0
    D=quad(lambda a:1/H(a),1/(1+z),1,epsabs=1e-13,epsrel=1e-12)[0]
    s=solve_ivp(lambda t,y:[H(y[0])*D],[0,1],[1/(1+z)],rtol=1e-11,atol=1e-13,dense_output=True)
    return lambda t:s.sol(np.asarray(t,float).ravel())[0].reshape(np.shape(t)),D
if __name__=="__main__":
    prof={'flat':lambda t:1+0*t,'de Sitter z=2':lambda t:1/(3-2*t),'matter z=3 (a=t^2)':lambda t:(.5+.5*t)**2,'radiation z=3':lambda t:.25+.75*t}
    for z in(.5,1,1.5,2,3,5,10): prof['our universe z=%g'%z]=lcdm(z)[0]
    print('%-22s %8s %8s %8s %8s   p2 p3 p4'%('ray','links','2 terms','4 terms','4t(22)'))
    for k,a in prof.items():
        q,R=p(a); print('%-22s %8.5f %8.5f %8.5f %8.5f'%(k,R,strength(a,B2),strength(a,B4),strength(a,E4)),'  %.5f %.5f %.5f'%(q[2],q[3],q[4]))
