"""The MEAN of the link rule, R(tau)=A exp(-pi tau^4/24) inside the light cone, in momentum space.
For timelike k with k^2=M^2, retarded transform int d4x R e^{i k.x}: hyperboloid integral gives  Im = -2 pi^2 A int tau^3 f(tau) J1(M tau)/(M tau) dtau,
while the massless pole contributes Im = + pi delta(k^2). Opposite sign => the SJ rule puts those modes in the vacuum with NEGATIVE energy.
Prediction for the weight per point of W at rest with energy -M: 2|Im|. Compared here with sprinklings."""
import sys
from lib import *
from scipy.special import j1,jn_zeros
from scipy.integrate import quad as q1
def g(M):return 4*np.pi**2*A*q1(lambda t:t**3*np.exp(-np.pi*t**4/24)*(j1(M*t)/(M*t) if M*t>1e-9 else .5),0,6,limit=400)[0]
Ms=np.array([.5,1,1.5,2,3,4,6]);pr=np.array([g(M) for M in Ms])
print('M          ',Ms);print('mean-rule wrong-sign weight',pr.round(3))
# check of the closed form: brute double integral at complex frequency M+i eps against 4 pi A int tau^3 f K1(x)/x, x=-i(M+i eps)tau
from scipy.special import kv
def closed(z):
    F=lambda t:t**3*np.exp(-np.pi*t**4/24)*kv(1,-1j*z*t)/(-1j*z*t);return 4*np.pi*A*sum(c*q1(lambda t:f(F(t)),1e-9,6,limit=500)[0] for c,f in((1,np.real),(1j,np.imag)))
for M in(1.,2.):
    z=M+.1j;I=0;t=np.linspace(0,150,15001)
    for ti in t[1:]:
        ta=np.linspace(0,min(ti,6.),601);r=np.sqrt(np.maximum(ti*ti-ta**2,0));I+=4*np.pi*np.trapezoid(ta*r*A*np.exp(-np.pi*ta**4/24),ta)*np.exp(1j*z*ti)*t[1]
    print(f'z={z}: brute {I:.4f} closed {closed(z):.4f}; on the real axis Im={closed(M+1e-7j).imag:.4f} = -g/2={-g(M)/2:.4f}')
for a in sys.argv[1].split(','):
    N,Rp=map(int,a.split('x'));P=[];Q=[];ws=[]
    for r in range(Rp):
        rng=np.random.default_rng(N+500+r);p,T=sprinkle(N,rng);C,n,s2=order(p);R=R_link(C,n);del C,n,s2;D=R-R.T;Ab,_,_=absD(D);h,mid=window(p,T);ws.append(Ab.diagonal()[mid].mean()/2)
        def S(o):c=h*np.cos(o*p[:,0]);s=h*np.sin(o*p[:,0]);return ((c@Ab@c+s@Ab@s)/2-(c@D@s))/(h@h)
        P.append([S(-M) for M in Ms]);Q.append([S(M) for M in Ms]);del Ab,D,R
    print(f'N={N} T={T:.1f} w={np.mean(ws):.3f}\n   energy one sign  ',np.mean(P,0).round(3),'\n   energy other sign',np.mean(Q,0).round(3),flush=True)
