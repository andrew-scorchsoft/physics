"""F1: average alone, unit kick at t=0 in one spatial mode q. Switch 1->2 at T/2 and drift 1->2 over T."""
import numpy as np, sys
from avg import *
T=float(sys.argv[1]) if len(sys.argv)>1 else 12.; dt=float(sys.argv[2]) if len(sys.argv)>2 else .02
ells=[float(x) for x in sys.argv[3].split(',')] if len(sys.argv)>3 else [1,.7071,.5,.3536,.25,.1768,.125]
n=int(round(T/dt)); t=np.arange(n+1)*dt
cases={'const':lambda x:1.,'switch':lambda x:1. if x<T/2-1e-9 else 2.,'drift':lambda x:1+x/T}
per=t>T-np.pi*1.  # last stretch, about one period of the square
print(f"T={T} dt={dt}. error = rms over window / rms of true wave over the same window. windows: all, and last pi/M")
print("  Ml    case    q  | frozen all  late | step-by-step all  late | fixed reference all late | local mass, no memory: all")
nodes=cheb(1,2,9 if T<13 else 30)  # more nodes when the phase sqrt(mu) T is large; 9 was too few at T=40
for ell in ells:
    K=Kernels(ell,T,nodes)
    for q in (0.,1.):
        l,Kn=K.modes(t,q)
        for nm,f in cases.items():
            mu=np.array([f(x) for x in t]); tr=true_wave(t,f,q,None)
            if nm=='switch':  # trapezoid at the jump: half-weight handled by averaging the two one-sided choices
                mu2=mu.copy(); 
            fr,st,fx=march(t,mu,l,Kn,nodes,None)
            if nm=='switch':
                j=int(round(T/2/dt)); mm=mu.copy(); mm[j]=1.; f2,s2,x2=march(t,mm,l,Kn,nodes,None); fr,st,fx=(fr+f2)/2,(st+s2)/2,(fx+x2)/2; fr[j]=tr[j]; fx[j]=tr[j]; st[j]=(st[j-1]+st[j+1])/2
            er=lambda z,w:np.sqrt(np.mean((z-tr)[w]**2)/np.mean(tr[w]**2)); al=t>=0
            loc=np.array([lagr(nodes,mu[i])@Kn[:,i] for i in range(len(t))])
            print(f"{ell:6.4f} {nm:7s} {q:.0f} | {er(fr,al):.5f} {er(fr,per):.5f} | {er(st,al):.4g} {er(st,per):.4g} | {er(fx,al):.5f} {er(fx,per):.5f} | {er(loc,al):.3f}",flush=True)
