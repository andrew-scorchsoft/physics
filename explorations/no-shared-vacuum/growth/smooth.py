"""Smooth averages in the Sorkin-Johnston state. f = normalised Gaussian of width sig in time and space,
phi(f) = sum f(x) phi_x. White noise of strength w would add w*sum f^2 to the variance.
Usage: smooth.py D rule web N reps seed"""
import sys,numpy as np
from webs import *
from scipy.integrate import quad
D,name,web,N,reps,seed=int(sys.argv[1]),sys.argv[2],sys.argv[3],*map(int,sys.argv[4:7])
rng=np.random.default_rng(seed)
def vac(sig,k0=0.):                                  # ordinary continuum value; average over cos and sin
    if D==4:                                         # f times cos/sin(k0 z)
        if k0==0: return 1/(16*pi**2*sig**2)
        g=lambda k:k*k/(2*k)/(4*pi**2)*np.exp(-sig**2*(k*k*2+k0*k0))*(np.sinh(2*sig**2*k*k0)/(2*sig**2*k*k0))*2
        return quad(lambda k:g(k)/2,1e-9,8)[0]
    if 'mass' in name:
        m=float(name.split('mass')[1]); return quad(lambda k:np.exp(-sig**2*(k*k+m*m+(k-k0)**2))/(4*pi*np.hypot(k,m)),-12,12)[0]/(1 if k0==0 else 2)
    return float('nan')
sigs=[1.,1.5] if D==4 else [1.,2.,3.]
K=2.5
rows=[]
for r in range(reps):
    p,T=(sprinkle if web=='random' else lattice)(D,N,rng); C,s=order(p); R=rule(name,C,s,D); del C,s
    lam,V=sj(R-R.T); del R
    diag=(V*V)@lam; row=[len(p),T,lam.sum()/len(p)]
    r2lab=(p**2).sum(1)
    for sg in sigs:
        c0=rng.uniform(-.5,.5,(12,D)); acc=[]
        for c in c0:
            q=p-c; f=np.exp(-(q**2).sum(1)/(2*sg*sg))/(2*pi*sg*sg)**(D/2)
            v=lam@((V.T@f)**2); g1,g2=f*np.cos(K*q[:,1]),f*np.sin(K*q[:,1])
            vk=(lam@((V.T@g1)**2)+lam@((V.T@g2)**2))/((g1**2).sum()+(g2**2).sum())
            acc.append([v,(f*f).sum(),(f*f)@diag/(f*f).sum(),vk])
        row+=list(np.mean(acc,0))
    rows.append(row); del V
a=np.array(rows); M=a.mean(0); E=a.std(0)/max(1,reps-1)**.5
print(f"D={D} {name} {web} N={M[0]:.0f} T={M[1]:.2f} webs={reps} | average w over region {M[2]:.4f}")
for i,sg in enumerate(sigs):
    v,f2,w,vk=M[3+4*i:7+4*i]; e=E[3+4*i:7+4*i]; V0=vac(sg)
    print(f"   width {sg}: w(middle)={w:.4f}  var={v:.5f}+-{e[0]:.5f}  vacuum={V0:.5f}  var/vacuum={v/V0:.3f}  (var-vacuum)/sum f^2={(v-V0)/f2:.3f}  off-shell noise per point={vk:.4f}+-{e[3]:.4f}",flush=True)
