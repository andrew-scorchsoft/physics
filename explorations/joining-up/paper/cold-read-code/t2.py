import numpy as np
from scipy.special import gamma as G
rng=np.random.default_rng(3)
# Lemma 2: F(k) by Monte Carlo over q in ball support, compare to 2E_k(2pi)^d<E^-d>
def run(d,m,q0,wid,nq=400000):
    # h = gaussian-ish bump truncated, support in kz>=0
    q=np.zeros((nq,d));q[:]=q0+wid*(2*rng.random((nq,d))-1)
    r=np.linalg.norm((q-q0)/wid,axis=1);h2=np.where(r<1,(1-r**2)**2,0)
    E=np.sqrt(m*m+(q**2).sum(1));w=h2/E;w/=w.sum()   # dmu|h|^2 normalised
    Em=(w*E**-d).sum();out=[]
    qz=q[:,-1]
    for Ek in np.geomspace(max(m*1.02,.05)*1.0+0.5,2000,60):
        k=np.sqrt(Ek*Ek-m*m)
        # solve E coshη+qz sinhη = Ek, η>=0
        A=(E+qz);B=(E-qz);disc=Ek*Ek-A*B;y=np.where(disc>=0,(Ek+np.sqrt(np.clip(disc,0,None)))/A,0)
        ok=(y>=1);sh=(y-1/np.where(y>0,y,1))/2;ch=(y+1/np.where(y>0,y,1))/2;kz=E*sh+qz*ch
        fr=np.where(ok,sh**(d-1)*ch/(k**(d-2)*np.where(ok,kz,1)),0)
        if d==1: fr=np.where(ok,ch*k/np.where(ok,kz,1),0)
        out.append((w*fr).sum()/(Ek*Em))
    return max(out)
for d in(1,2,3):
    for m in(0,1):
        q0=np.zeros(d);q0[-1]=1.;print('Lemma2',d,m,'max F/bound',run(d,m,q0,.5), 'tight',run(d,m,np.r_[np.zeros(d-1),.0501 if m else 1.],.05))
print('|S^0|=',2*np.pi**.5/G(.5),' so |S^{d-1}|/d at d=1 is 2, paper says V1=1')
# Direct check that weight without turns and with |S^0|=2 breaks the bound in d=1 (right-moving packet, no reflection)
print('d=1: factor needed: with |S^0|=2 and no reflection ratio would be 2x above')
# (4) with a packet having qz<0: kz<0 packets
def naive(d,m,qz0,Gam):
    # narrow packet at qz0; swept F vs bound
    E=np.hypot(m,qz0);et=np.linspace(0,np.arccosh(Gam),200001);kz=E*np.sinh(et)+qz0*np.cosh(et);Ek=E*np.cosh(et)+qz0*np.sinh(et)
    # F(k)= sum over roots 2(2pi)^d sinh^{d-1}cosh/(|k|^{d-2}|kz|)
    with np.errstate(divide='ignore'): r=np.sinh(et)**(d-1)*np.cosh(et)/(np.abs(kz)**(d-1))/(Ek/E**d)
    return np.nanmax(r[np.abs(kz)>1e-2*E])
for qz in(0.,-1,-3): print('d=3 m=1 narrow packet qz=',qz,'max F/bound',naive(3,1,qz,1e4))
# Theorem 1(b) Parseval constant, 1+1: int dt dx |<chi|psi_tx>|^2 <= (2pi)^2 w |chi|^2
n=256;p=np.linspace(-8,8,n,endpoint=False);dp=p[1]-p[0];P,Eg=np.meshgrid(p,p)
psi=np.exp(-((P-1)**2+(Eg-3)**2)/2);psi/=np.sqrt((abs(psi)**2).sum()*dp*dp);w=(abs(psi)**2).max()
chi=np.exp(-((P-1)**2+(Eg-3)**2)*8)*np.exp(1j*P);
amp=np.fft.fft2(np.conj(chi)*psi)*dp*dp;dx=2*np.pi/(n*dp)
print('Parseval ratio',(abs(amp)**2).sum()*dx*dx/((2*np.pi)**2*w*(abs(chi)**2).sum()*dp*dp))
