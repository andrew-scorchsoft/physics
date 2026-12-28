"""Referee 5. Numbers in the proofs, worked out again. No code shared with the folder."""
import numpy as np
from scipy.integrate import quad,dblquad
from scipy.special import gamma
from math import pi,sqrt,sin,cos,tan
print("S, D=2,3,4:",2.,gamma(5/3)*(12/pi)**(2/3),sqrt(6))
ret=2*6*pi**2*quad(lambda u:(u*u+(1-u)**2)**2,0,1)[0]
# two below, two above; numerically over u,z0,rho
f=lambda z,u:quad(lambda r:(u-(r+z)/2)**2,z,2*u-z)[0]
a=2*2*9*pi**2*4*pi*dblquad(f,0,1,0,lambda u:u)[0]
b=4*9*pi**2*dblquad(lambda z,u:4*pi/3*z**3,0,1,0,lambda u:u)[0]
m2=2*pi*sqrt(6)/3
print("moments:",m2,"loops:",ret,a,b,"sum",ret+a+b,"lower",.5*m2**1.5/sqrt(ret+a+b),"upper",.5*sqrt(m2)); k=1/(2*pi*sqrt(6)); lo,hi=.5*m2**1.5/sqrt(ret+a+b)*k,.5*sqrt(m2)*k
print("D=2,3 lower/upper:",.5*4**1.5/sqrt(32),.5*2,"|",.5*(pi*2.2060)**.5/sqrt(2),.5*(pi*2.2060)**.5)
T=13.8e9*365.25*86400/5.391e-44; l=1.6163e-35
print("T/l=%.3g; W between %.3g and %.3g; crossing sqrt(w): %.2f to %.2f micrometres; energy hbar c/sigma %.3f to %.3f eV"%(T,lo*T,hi*T,sqrt(lo*T)*l*1e6,sqrt(hi*T)*l*1e6,.19733/(sqrt(hi*T)*l*1e6),.19733/(sqrt(lo*T)*l*1e6)))
# vacuum variance for a Gaussian of width sigma=1: 1/(16 pi^2)
print("vacuum variance, sigma=1:",quad(lambda q:4*pi*q*q/((2*pi)**3*2*q)*np.exp(-2*q*q),0,9)[0],1/(16*pi**2),"; int f^2:",(1/(4*pi))**2)
print("Theorem 2, exact trace against the bounds (N, h/4, mean tr|A|, h/2):")
rng=np.random.default_rng(1)
for N in (50,200,800):
    h=np.abs(1/np.tan((2*np.arange(1,N+1)-1)*pi/2/N)).sum(); i=np.arange(N); H=np.sign(i[None]-i[:,None]); t=[]
    for _ in range(5): q=rng.permutation(N); t.append(np.abs(np.linalg.eigvalsh(.25j*(H+H[np.ix_(q,q)]))).sum())
    print("  ",N,h/4,np.mean(t),h/2)
# past links in a big-bang universe, scale factor eta^n, conformal time eta=1 now, large density
def frw(n):
    def g(e): # e: conformal time of the earlier point
        av=quad(lambda x:6*x*(1-x)*(e+(1-e)*x)**(4*n),0,1)[0]; return 2*pi*(1-e)*e**(4*n)*sqrt(6/av)
    N=quad(g,0,1)[0]; t=lambda e:e**(n+1)/(n+1); inv=quad(lambda e:g(e)/t(e),0,1)[0]
    return N/t(1)**2,inv/t(1)
for n,name,c in ((1,"radiation",2*pi*sqrt(6)/5),(2,"matter",9*pi*sqrt(6)/28)):
    A,B=frw(n); print(name,"past links / t^2 sqrt(rho): %.4f, report %.4f; sum over past links of 1/t_y, over t: %.4f"%(A,c,B))
# de Sitter slab, SJ from the discretised kernel of one mode, compared with sqrt(Qs/Qc)
def sj(K,T,n=1200):
    x,w=np.polynomial.legendre.leggauss(n); t=x*T; w=w*T/np.cos(t)**4                 # volume measure cos^-4
    M=np.cos(t)[:,None]*np.cos(t)[None]*np.sin(K*(t[None]-t[:,None]))/K; s=np.sqrt(w)
    e,V=np.linalg.eigh(1j*s[:,None]*M*s[None]); o=e>1e-9*e.max(); W=((V[:,o]*e[o])@V[:,o].conj().T).real/s[:,None]/s[None]; i=n//2; return W[i,i]/np.cos(t[i])**2*2*K
def Q(K,T): return quad(lambda t:cos(K*t)**2/cos(t)**2,-T,T,limit=500)[0],quad(lambda t:sin(K*t)**2/cos(t)**2,-T,T,limit=500)[0]
print("de Sitter slab, variance of mode K at t=0 over the usual one: from the kernel, sqrt(Qs/Qc), odd-K limit")
for T in (1.2,1.5,1.56):
    for K in (1,2,3): c,s=Q(K,T); print("  T",T,"K",K,"%.4f %.4f %.4f"%(sj(K,T),sqrt(s/c),sqrt(2*tan(T)/pi/K)))
