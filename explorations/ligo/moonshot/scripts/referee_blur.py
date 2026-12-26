"""Referee: blurring toy judged on the whole response, not one instant. Similarity of C(s) and C(s+T), s in (0,0.95T)."""
import numpy as np
from referee_zero_line import ladder
def spin(J):
    m=np.arange(-J,J+1.); c=np.sqrt(J*(J+1)-m[:-1]*(m[:-1]+1))/2; return m+J,(np.diag(c,1)+np.diag(c,-1))/np.sqrt(J/2)
def run(E,O,psi,F,steps=120):
    dt=2*np.pi/steps; h=np.exp(-.5j*E*dt); l,V=np.linalg.eigh(O); phi=O@psi; c=[]; p0=(abs(psi)**2*E).sum()
    k=lambda v,x:V@(np.exp(-1j*x*l)*(V.T@v))
    for i in range(2*steps):
        c.append(-2*np.vdot(psi,O@phi).imag)
        if i==steps: q=np.sqrt((abs(psi)**2*(E-p0)**2).sum())
        x=F*np.cos((i+.5)*dt)*dt; psi=h*k(h*psi,x); phi=h*k(h*phi,x)
    c=np.array(c); a,b=c[2:114],c[122:234]; return q,(a@b)/np.sqrt(a@a*(b@b)),np.sqrt(b@b/(a@a))
for name in ("random, 24 hidden states","random, 1 state per level","spin J=20 from 10 up"):
    for F in (0,.1,.2,.5,1.):
        r=[]
        for s in range(6):
            if name[0]=="s": E,O=spin(20); psi=np.zeros(41,complex); psi[10]=1
            else:
                d=24 if "24" in name else 1; L=25; E,O=ladder(L,d,s); g=np.random.default_rng(50+s); v=g.standard_normal(d)+1j*g.standard_normal(d)
                psi=np.zeros(L*d,complex); psi[12*d:13*d]=v/np.linalg.norm(v)
            r.append(run(E,O,psi,F))
        r=np.array(r); print(name,"drive",F,"levels moved %.2f similarity %.2f +- %.2f size ratio %.2f"%(r[:,0].mean(),r[:,1].mean(),r[:,1].std(),r[:,2].mean()),flush=True)
