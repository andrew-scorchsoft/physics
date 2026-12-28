"""Mean strength of tree rules. For a point z of the interval let d-, d+ be the numbers of interval points below and above it.
q_jk = average over z of C(d-,j) C(d+,k) / C(n-1;j,k) divided by its flat value, symmetrised in j,k. Its exact mean in a
thin interval is  int w(1-w) g L^j U^k dw / (flat) / A^(1+j+k),  g=a^4, L(w)=(6/w) int_0^w v(w-v)g, U = mirror image."""
import numpy as np
from scipy.special import beta
import profile as P
T4={(0,0):1705/48,(1,0):-3213/32,(2,0):825/8,(3,0):-3575/96}    # unique solution, exact to order (affine length)^4
G4={(0,0):9251/192,(1,0):-2217/16,(2,0):3795/28,(3,0):-19305/448,(2,2):-715/672}  # right to fourth order in ray length, for any smooth tide
T2={(0,0):25/4,(1,0):-21/4}
def LU(a,N=4000):
    x,w=np.polynomial.legendre.leggauss(8); h=1/N; s=((np.arange(N)[:,None]+(x+1)/2)*h); W=w*h/2
    g=np.asarray(a(s.ravel())).reshape(s.shape)**4; J=P.IM(x).T*h/2
    def cum(f): return np.concatenate([[0],np.cumsum((f*W).sum(1))])[:-1][:,None]+f@J
    def L(g): return 6*(cum(s*g)-cum(s*s*g)/s)
    return s,W*np.ones_like(s),g,L(g),L(g[::-1,::-1])[::-1,::-1]
def tree(a,jk):
    s,W,g,L,U=LU(a); A=6*np.sum(W*s*(1-s)*g); q={}
    for j,k in jk:
        q[j,k]=np.sum(W*s*(1-s)*g*(L**j*U**k+L**k*U**j))/2/beta(2+2*j,2+2*k)/A**(1+j+k)
    return q,float(a(np.array(0.))*a(np.array(1.))/np.sqrt(A))
def strength(a,B):
    q,R=tree(a,B); return R*sum(b*q[k] for k,b in B.items())
if __name__=="__main__":
    prof={'flat':lambda t:1+0*t,'de Sitter z=2':lambda t:1/(3-2*t),'matter z=3 (a=t^2)':lambda t:(.5+.5*t)**2,'radiation z=3':lambda t:.25+.75*t}
    for z in(.5,1,1.5,2,3,5): prof['our universe z=%g'%z]=P.lcdm(z)[0]
    print('%-22s %8s %8s %8s %8s   means of q10 q20 q30'%('ray','links','T2','T4','G4'))
    for k,a in prof.items():
        q,R=tree(a,T4); print('%-22s %8.5f %8.5f %8.5f %8.5f'%(k,R,strength(a,T2),strength(a,T4),strength(a,G4)),'  %.5f %.5f %.5f'%(q[1,0],q[2,0],q[3,0]))
