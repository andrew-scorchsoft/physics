"""D263 route R-BREAK. All modes on the light cone, constant numerators, conserved sources.
Exchange (units 4 pi G, c=1), pole part 1/(k^2-w^2) times
  a rho rho' + b(rho S'+S rho') + C g.g' + d S S' + e T_ij T'_ij ,  S = T_ii.
Matching first post-Newtonian gravity: a=b=1, C=-4. Which d,e are healthy, and what do they radiate?"""
import numpy as np, sympy as sp
d,e,t,u,eta,dl=sp.symbols('d e t u eta delta',real=True); C=-4
# on shell, k along z: rho=T_zz, g_i=T_zi (from conservation)
h1=C+2*e
h0=sp.expand(t**2+2*t*(t+u)+C*t**2+d*(t+u)**2+e*(t**2+u**2/2))
M=sp.Matrix([[h0.coeff(t,2),h0.coeff(t,1).coeff(u,1)/2],[h0.coeff(t,1).coeff(u,1)/2,h0.coeff(u,2)]])
S={e:2+eta,d:-1+dl}
print('helicity 1 weight:',sp.factor(h1.subs(S)))
print('helicity 0 matrix:',M.subs(S).applyfunc(sp.factor),' det:',sp.factor(M.subs(S).det()))
print('=> healthy iff eta>=0 and delta>=-eta/3; excess over GR = eta*(T_ij T_ij - S^2/3)+(delta+eta/3) S^2 >= 0')

# numerical check of the power by angular quadrature
def quad(n=24):
    x,w=np.polynomial.legendre.leggauss(n); ph=2*np.pi*np.arange(2*n)/(2*n)
    X,P=np.meshgrid(x,ph,indexing='ij'); W=np.outer(w,np.full(2*n,np.pi/n))
    s=np.sqrt(1-X**2); return np.stack([s*np.cos(P),s*np.sin(P),X],-1).reshape(-1,3),W.ravel()
N,W=quad()
def flux(T,a,b,Cc,dd,ee):
    g=N@T; r=np.einsum('ni,ni->n',g,N); s=np.trace(T)
    return (W*(a*r*r+2*b*r*s+Cc*(g*g).sum(1)+dd*s*s+ee*(T*T).sum())).sum()/(4*np.pi)
def orbit(ecc,n=4000):                     # I_ij third derivative/2 = d/dt of int T_ij, G=M=mu=a=1
    E=2*np.pi*np.arange(n)/n; q=np.sqrt(1-ecc**2)
    r=1-ecc*np.cos(E); w=r                  # dt = r dE
    x=np.stack([np.cos(E)-ecc,q*np.sin(E)],-1); v=np.stack([-np.sin(E),q*np.cos(E)],-1)/r[:,None]
    rd=(x*v).sum(1)/r; Td=np.zeros((n,3,3))
    A=-x/r[:,None]**3; J=-v/r[:,None]**3+3*x*(rd/r**4)[:,None]
    # int T_ij = v_i v_j + (x_i a_j + a_i x_j)/2 ; derivative:
    for i in range(2):
        for j in range(2):
            Td[:,i,j]=A[:,i]*v[:,j]+v[:,i]*A[:,j]+.5*(v[:,i]*A[:,j]+x[:,i]*J[:,j]+J[:,i]*x[:,j]+A[:,i]*v[:,j])
    return Td,w/w.sum()
def power(ecc,*c):
    Td,w=orbit(ecc,400); return sum(wi*flux(T,*c) for T,wi in zip(Td,w))
gr=(1,1,-4,-1,2)
for ecc in (0,.0878,.6171):
    P0=power(ecc,*gr)
    f=(1+73/24*ecc**2+37/96*ecc**4)/(1-ecc**2)**3.5
    print(f'e={ecc}: GR power/Peters-Mathews={P0/(32/5*f)/ (1):.6f}',
          ' settled scalar + three photons:',round(power(ecc,1,1,-4,1,4)/P0,4))
rng=np.random.default_rng(0); worst=9
for _ in range(300):
    et=rng.exponential(1); de=-et/3+rng.exponential(1); T=rng.normal(size=(3,3)); T=T+T.T
    worst=min(worst,flux(T,1,1,-4,-1+de,2+et)/flux(T,*gr))
print('smallest P/P_GR over 300 random healthy media and sources:',round(worst,4))
