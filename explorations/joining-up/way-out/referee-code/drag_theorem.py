"""Referee's checks of section 7."""
import numpy as np
from scipy.integrate import quad, dblquad
rng=np.random.default_rng(4)
print("1. POISSON KERNEL P_Y=(8/pi^3)Y^4/|k^2-(w+iY)^2|^4 must turn e^{-i(w t-k.x)} into e^{-Y t} for (t,x) in the past-cone's mirror (t>|x|)")
Y=1.
def J(a,m): return quad(lambda u:(u**m/(1+u*u)**2)*(np.cos(a*u) if m%2==0 else np.sin(a*u)),-np.inf if False else 0,400,limit=2000)[0]*2
for t,r in ((1.,.5),(2.,.3),(1.5,1.2)):
    # u=w+k,v=w-k: 4 pi k sin(kr)/r cos(wt) dk dw over k>0 = half of all k
    f=lambda k,w:4*np.pi*k*np.sin(k*r)/r*np.cos(w*t)*8/np.pi**3/(((w+k)**2+1)*((w-k)**2+1))**2
    w=np.linspace(-150,150,12001);k=np.linspace(0,150,6001);W,K=np.meshgrid(w,k,indexing='ij');I=np.trapezoid(np.trapezoid(f(K,W),k,axis=1),w)
    print("   t=%.1f r=%.1f: %.5f, exact %.5f"%(t,r,I,np.exp(-t)))
print("2. Is the 'escape' medium really unsound region by region?  1+1 dims: a free field Phi, mass 1, driven through its second space derivative:")
print("   H = -Phi phi'' , so Phi_tt-Phi_xx+Phi=phi''.  Energy the medium holds inside a past cone, against the two ways of booking the work")
L=16.;n=1024;dx=2*L/n;x=np.arange(n)*dx-L;dt=dx/2;kk=2*np.pi*np.fft.fftfreq(n,dx)
def d2(f): return np.fft.ifft(-kk**2*np.fft.fft(f)).real
lo=[1e9,1e9];res=[]
for trial in range(60):
    a=[(rng.normal(),rng.uniform(-2,2),rng.uniform(-2,1),rng.uniform(.5,1.2),rng.uniform(-3,3),rng.uniform(0,6)) for _ in range(4)]
    phi=lambda t:sum(A*np.exp(-((x-x0)**2+(t-t0)**2)/2/s**2)*np.cos(q*t+p) for A,x0,t0,s,q,p in a)
    t=-7.;P=np.zeros(n);V=np.zeros(n);W1=W2=0;tot=0
    while t<0:
        o=d2(phi(t));V+=dt/2*(d2(P)-P+o);Pm=P.copy();P=P+dt*V;tm=t+dt/2;c=np.abs(x)<=-tm
        o2=d2(phi(tm));W1+=(o2*V)[c].sum()*dx*dt;W2+=(phi(tm)*d2(V))[c].sum()*dx*dt;tot+=np.abs(o2*V)[c].sum()*dx*dt
        t+=dt;o=d2(phi(t));V+=dt/2*(d2(P)-P+o)
    res.append((W1/tot,W2/tot))
res=np.array(res);print("   60 random drives. Work on the medium, source phi'': least %.4f (never negative). phi d/dt(chi*phi), the page's definition: least %.2f, negative in %d"%(res[:,0].min(),res[:,1].min(),(res[:,1]<0).sum()))
print("3. Odd 'contact terms' would let any drag through: D = c w^5 is itself a local contact term. Re(-iw * i c w^5)=Re(c w^6) at w=iY: %.0f"%((1j)**6).real)
print("4. Borderline of step 4: D=w^a at fixed s. a<1 passes step 3; pairs up to K then grow as K^(2-a)>=K")
for a in (0,.5,.9): print("   a=%.1f: exponent %.2f"%(a,np.log(quad(lambda w:w/(2*w**a+1),1,1e6,limit=500)[0]/quad(lambda w:w/(2*w**a+1),1,1e4,limit=500)[0])/np.log(100)))
