"""q2=1 interface from (2.86),(2.90) at finite alpha, ltil; then the Ramond wall with the finite-modulus
transverse correlator; then a deformation of the COO local coordinates."""
import numpy as np
from scipy.integrate import quad
def fbeta(b,L): # any f with f(1/b)=-f(b), f(2L)=(3-4L^2)/(8L^2)
    k=(3-4*L*L)/(8*L*L)/((4*L*L-1)/(4*L*L+1)); return k*(b*b-1)/(b*b+1)
def curve(b,al,L,q=1.,r=1.):
    A=al*L*r;f=fbeta(b,L)
    W1=np.array([[A,A*b],[-b-L*f,1-L*f*b]]);W2=np.array([[A,-A*b],[b+L*f,1-L*f*b]])
    M=np.linalg.inv(W2)@np.array([[0,-q],[1,0]])@W1; M=M/np.sqrt(abs(np.linalg.det(M)))
    ev,V=np.linalg.eig(M); o=np.argsort(abs(ev)); v=(ev[o[0]]/ev[o[1]]).real
    p=[V[0,i]/V[1,i] for i in o]                       # fixed points
    zh=(1j-p[0])/(1j-p[1]); u=abs(np.angle(-zh)) ; u=min(u,np.pi)
    return -np.log(v),u
for al,L in((1e3,7.),(1e4,20.)):
    for b in(1/(2*L),.3,1.,2.5,2*L):
        T,u=curve(b,al,L); u2=2*np.arctan(1/b)
        print('alpha=%g ltil=%g beta=%.3f  T=%.8f  2ln(alpha ltil sin u)=%.8f   u=%.6f (2arccot b=%.6f, pi-%.6f)'%(al,L,b,T,2*np.log(al*L*np.sin(u2)),u,u2,np.pi-u2))
n=np.arange(1,40)
def fn(v):
    P=lambda z,s:np.prod([1+2*s*v**k*np.cos(z)+v**(2*k) for k in n],axis=0)
    E=lambda z:2*np.sin(z/2)*P(z,-1)/np.prod(1-v**n)**2
    t2=lambda z:2*np.cos(z/2)*P(z,1)*np.prod(1-v**n)
    return E,t2
s=np.linspace(0,2*np.pi,64,endpoint=False)
def Ft(u,T,x=None):  # transverse, nu=2, xi_0 averaged over the whole neck circle; units <..>/16 ; exact in v
    v=np.exp(-T);E,t2=fn(v); X=s+1j*T/2
    g=np.mean(t2(X-u)*E(X+u)/(t2(X+u)*E(X-u)))
    Z=(t2(0.)/np.prod(1-v**n)**3)**4/16
    return (Z*g*8*t2(2*u)/(t2(0.)*E(2*u))).real
def wall(al,L,N=4000,r=lambda u:1.):
    lb=np.linspace(-np.log(2*L),np.log(2*L),N+1); pts=[]
    for l in lb:
        b=np.exp(l);pts.append((curve(b,al,L,r=r(2*np.arctan(1/b)))[0],2*np.arctan(1/b)))
    T=np.array([p[0] for p in pts]);u=np.array([p[1] for p in pts]); F=np.array([Ft(a,c) for a,c in zip(u,T)])
    return -np.sum((F[1:]+F[:-1])/2*np.diff(T))   # beta increasing = u decreasing; wall runs along +u
print('wall, transverse: numeric(finite alpha) vs 16L-8pi+12/L')
for al,L in((200,5.),(200,10.),(500,20.)):
    print(al,L,wall(al,L),16*L-8*np.pi+12/L)
print('deformed COO coordinates w_i -> r w_i, 2 ln r = eps sin^2 u: shift -> 4 pi eps as L->oo; at finite L 4 eps int 2cos^2 u')
for eps in(.1,-.3):
    print(eps,wall(200,10.,r=lambda u:np.exp(eps*np.sin(u)**2/2))-wall(200,10.),4*eps*(lambda u0:np.pi-2*u0-np.sin(2*u0))(2*np.arctan(1/20)))
