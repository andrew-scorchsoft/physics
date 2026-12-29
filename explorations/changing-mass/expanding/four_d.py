"""Four dimensions, averaged only, no sprinkling. Conformally coupled scalar in a spatially flat universe.
PART 1. Two events at rest, inside the light cone, density -> infinity.
 True wave: G4(eta,r) = -(1/2 pi r) d/dr G2(eta,r) /(a a'), with G2 the 2D wave of mass m a(eta) in flat coordinates.
 Counts only: -(m/4 pi tV) J1(m tV), tV from the 4-volume.  Chain clock: -(m/4 pi tau) J1(m tau), tau the elapsed time.
PART 2. How fast the noise grows when a mass squared dmu is inserted at each stop, links as hops (Johnston), leading order.
 Hops are nearly light-like, with e^(-rho V), V=(pi/24) s^4 A, A=6 int w(1-w)a^4 dw along the ray. Sum over space gives, with k=0.2549|dmu| l,
   U(e) = S(e,e1) + int k^2 S(e,e') a'^4 U(e') de',  S = (e-e')/sqrt(A(e',e)).
 If sqrt A = a a' (exact in de Sitter) then f=aU obeys f'' = k^2 a^2 f: a tachyon of mass k in the same universe."""
import numpy as np
from scipy.integrate import solve_ivp,quad
from scipy.special import j1
import sys
sys.argv=['x']; exec(open('phase.py').read().split('print("1.')[0])
def G4(a,e1,e2,m):   # sum over k: G4(eta,0)= (1/2pi^2) int k^2 chi_k dk ; use tail only: subtract the massless part sin(k d)/k, smooth cut
    d=e2-e1; L=60/d*3
    n=4000; h=d/n
    # 2D grid: g on characteristics, p=eta-x, q=eta+x measured from e1; need d^2/dr^2 at r=0 on eta=e2
    def grid(n):
        h=d/n*1.0; w=4; M=n+w
        g=np.ones(M+1); rows=[]
        for i in range(M):
            q=np.empty(M+1); q[0]=1
            e=e1+(i+np.arange(M)+1)*h/2; W=m*m*a(e)**2*h*h/4
            gg=g.tolist(); WW=W.tolist(); c=1.; qq=[1.]
            for j in range(M):
                c=(gg[j+1]+c-gg[j]-WW[j]*(gg[j]+gg[j+1]+c)/4)/(1+WW[j]/4); qq.append(c)
            g=np.array(qq); rows.append(g[max(0,n-w):n+w+1]) if i+1>=n-w else None
        rows=np.array(rows) # index i=n-w..n+w , j same
        f=lambda s: rows[w+s][w-s]/2   # p=n+s,q=n-s : r = s*h
        return (-f(2)+16*f(1)-30*f(0)+16*f(-1)-f(-2))/(12*h*h)
    A=grid(400);B=grid(800); return -(B+(B-A)/3)/(2*pi)/(a(e1)*a(e2))
print("PART 1. Value of the wave between two events at rest x 4 pi tau/m x sqrt(m tau) (so its size is about 0.8 x focusing factor)")
for nm,a,ei,m in (("de Sitter, m=20H",lambda e:-1/e,lambda t:-np.exp(-t),20.),("radiation from t=0.1, m=20",lambda e:e,lambda t:np.sqrt(2*t),20.)):
    t1=0. if nm[0]=='d' else .1; print(" ",nm)
    acc=[]
    for T in (.25,.5,.8,1.,1.2,1.4,1.6,1.8,2.,2.08,2.16,2.24):
        e1,e2=ei(t1),ei(t1+T); s=4*pi*T/m*np.sqrt(m*T); tV=tV4(V4(a,e1,e2))
        tr=G4(a,e1,e2,m)*s; co=-m/(4*pi*tV)*j1(m*tV)*s; ck=-m/(4*pi*T)*j1(m*T)*s
        print("   tau=%4.2f  true %7.3f   chain clock %7.3f   counts only %7.3f   (count clock out by %.2f rad)"%(T,tr,ck,co,m*(tV-T)),flush=True)
print("\nPART 2. Noise growth. X=k*t is the flat-space exponent of the mean square")
def U(a,es,k):   # es grid; returns U a normalised by the k=0 answer
    n=len(es); w=(np.arange(64)+.5)/64; w0=6*w*(1-w)/64
    S=np.zeros((n,n))
    for i in range(1,n):
        E=es[:i,None]*(1-w)+es[i]*w; S[i,:i]=(es[i]-es[:i])/np.sqrt((w0*a(E)**4).sum(1)/w0.sum())
    kk=k(es)**2*a(es)**4; dw=np.gradient(es); u=np.zeros(n)
    for i in range(1,n): u[i]=S[i,0]+(S[i,1:i]*kk[1:i]*u[1:i]*dw[1:i]).sum()
    return u[1:]/S[1:,0]
r=lambda e:e
for X in (.1,.3,1,3,10):
    es=np.sqrt(2*np.linspace(.0,1,1500)[1:]); u=U(r,es,lambda e:0*e+X); s=solve_ivp(lambda x,y:[y[1],X*X*x*x*y[0]],(0,np.sqrt(2)),[0,1],rtol=1e-10).y[0,-1]/np.sqrt(2)
    print("  radiation, steady dmu, k t=%5.1f: mean square up by %10.4g   (tachyon equation %10.4g, flat sinh %10.4g)"%(X,u[-1],s,np.sinh(X)/X))
t60=np.exp(np.linspace(0,25.4,3000)); 
for n,X in (("Higgs",.0047),("top",.0089),("made-up, large",.3)):
    es=np.sqrt(2*t60); u=U(r,es,lambda e:X/(e*e/2))[-1]; p=(1+np.sqrt(1+16*X*X))/2
    print("  after the electroweak switch, dmu falling as 1/t, X=%.4f, to 1 s: mean square up by a factor 1+%.2g (power law %.2g; flat-rate exponent was %.2g)"%(X,u-1,np.exp(12.7*(p-1))-1,X*25.4))
