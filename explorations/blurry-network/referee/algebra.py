"""Referee checks of N1, N2, N4, written from the claims, not from ../nogo/checks.py."""
import numpy as np, itertools
rng=np.random.default_rng(3)
def herm(d): a=rng.normal(size=(d,d))+1j*rng.normal(size=(d,d)); return a+a.conj().T
# N1, two observers only: a sharp qubit question and its opposite
E=np.diag([1.,0]); W=np.array([1,1])/2**.5
print('N1 two observers: averages',W@E@W,W@(np.eye(2)-E)@W,' |(E-1/2)W| =',np.linalg.norm(E@W-W/2),'(0 would be a coin)')
# N1, joint measurement: E1=E2=E3=1/2. Joint device for a pair with outcomes (yes,no),(no,yes) at 1/2 each
G={(1,0):.5,(0,1):.5,(1,1):0,(0,0):0}
print('N1 joint device: marginals',G[1,0]+G[1,1],G[0,1]+G[1,1],' P(both yes)=',G[1,1],' but <E1 E2>=0.25: the coins are perfectly anticorrelated')
# N1 odd cycle: x_i + x_{i+1} = 1 round a cycle has the single solution 1/2 iff length is odd
for n in (3,4,5,6,7):
    M=np.eye(n)+np.roll(np.eye(n),1,axis=1); print('  cycle',n,'only solution is 1/2:',np.linalg.matrix_rank(M)==n)
# N2: sharp example (simplex) and random attack
bound=lambda n:(n-2)**2/(8*(n-1)**2)
for n in (3,4,6,10):
    g=np.eye(n)-1/n; ev,U=np.linalg.eigh(g); w=(U*np.sqrt(abs(ev)))/np.sqrt(1-1/n)          # rows: simplex
    v=np.hstack([np.ones((n,1)),w])/2**.5; O=np.eye(n+1)[0]
    P=[np.outer(a,a) for a in v]
    p=max(np.linalg.norm(P[j]@P[i]@O)**2 for i,j in itertools.permutations(range(n),2))
    print('N2 n=%d bound %.6f simplex %.6f'%(n,bound(n),p))
worst=9
for t in range(30000):
    d=rng.integers(2,7); O=np.eye(d)[0]; s=[]
    for i in range(3):
        # random projection with <O|P|O>=1/2: P contains (O+w)/sqrt2, kills (O-w)/sqrt2, random on the rest
        w=rng.normal(size=d)+1j*rng.normal(size=d); w[0]=0; w/=np.linalg.norm(w); a=(O+w)/2**.5; b=(O-w)/2**.5
        Pi=np.outer(a,a.conj()); R=np.eye(d)-Pi-np.outer(b,b.conj()); _,V=np.linalg.eigh(R@herm(d)@R+1e3*(np.eye(d)-R))
        for k in range(rng.integers(0,d-1)): Pi=Pi+np.outer(V[:,k],V[:,k].conj())
        s.append(Pi)
    worst=min(worst,max(np.linalg.norm(s[j]@s[i]@O)**2 for i,j in itertools.permutations(range(3),2)))
print('N2 smallest max-pair in 30000 random triples',worst,'>= 1/32 =',1/32)
# N4: count for one-particle sky, and the many-body count
from scipy.integrate import quad
from numpy.polynomial.legendre import leggauss, legvander
for h in (3.,5.):
    print('N4 h=%g overlap average a=%.5f, h^2/sinh^2 h=%.5f'%(h,quad(lambda r:r,0,2*h)[0]/(2*np.sinh(h)**2),h*h/np.sinh(h)**2))
    # power of xi_u in each angular momentum: c_l = <xi,P_l> (2l+1)^(1/2)
    lo=-np.log(np.cosh(h)+np.sinh(h)); s,ws=leggauss(1500); s=(s+1)/2*(-2*lo)+lo; ws=ws*(-lo)   # s = ln D, D=ch-sh c
    D=np.exp(s); c=(np.cosh(h)-D)/np.sinh(h); L=int(6*np.exp(h)); pw=(2*np.arange(L)+1)*((ws*D/(2*np.sinh(h))/D)@legvander(c,L-1))**2
    for e in (.1,.01):
        J=np.argmax(1-np.cumsum(pw)<e); print('   e=%g: need J=%d, states %d; exp(2h)ln^2(1/e)/16=%.0f'%(e,J,(J+1)**2+1,np.exp(2*h)*np.log(1/e)**2/16))
