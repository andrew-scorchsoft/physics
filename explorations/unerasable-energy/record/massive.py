"""Massive mediators. 1. Moving a charge shell from centre to edge at fixed Q: Klein-Gordon solver vs closed form.
2. Best achievable record with one, two, or several masses (linear programme) and its cost.
3. Non-conservation: longitudinal energy release Q''^2/(4 pi m^2), solver vs formula. 4. Numbers."""
import numpy as np
from scipy.optimize import linprog
i0=lambda v:np.where(np.abs(v)<1e-6,1+np.asarray(v)**2/6,np.sinh(np.maximum(np.abs(v),1e-9))/np.maximum(np.abs(v),1e-9))
def solve(m,src,T,r0,Rmax,dr=.02,flux=False):
    N=int(Rmax/dr); r=np.arange(1,N+1)*dr; dt=dr*.9; u=np.zeros(N);um=u.copy(); j=int(round(r0/dr))-1; out=0;t=0
    while t<T:
        lap=np.empty(N); lap[1:-1]=(u[2:]-2*u[1:-1]+u[:-2]); lap[0]=u[1]-2*u[0]; lap[-1]=0
        up=2*u-um+dt*dt*(lap/dr**2-m*m*u+r*src(r,t)); up[-1]=u[-2]+0
        if flux:
            ph=lambda k:u[k]/r[k]; out+=-4*np.pi*r[j]**2*((up[j]-um[j])/(2*dt)/r[j])*((ph(j+1)-ph(j-1))/(2*dr))*dt
        um,u=u,up; t+=dt
    return (out if flux else u[j]/r[j])
smooth=lambda v:(lambda v:v**3*(10-15*v+6*v*v))(np.clip(v,0,1))
def shell(a,wd=.1):
    def f(r,t):
        c=a(t); g=np.exp(-((r-c)/wd)**2/2); return g/(4*np.pi*np.sum(g*r*r)*(r[1]-r[0]))
    return f
m=1.
res=[]
for a1 in (.3,1.):
    a=lambda t:.3+(a1-.3)*smooth((t-25)/20); f0=shell(a); f=lambda r,t:f0(r,t)*smooth(t/25); r=np.arange(1,4000)*.001; g=f(r,1e3)
    ex=np.exp(-m*1.6)/(4*np.pi*1.6)*np.sum(4*np.pi*r*r*g*i0(m*r))*.001
    res.append((solve(m,f,65,1.6,50),ex))
print("1. outside field, mR=1: solver %.6f %.6f ; closed form %.6f %.6f"%(res[0][0],res[1][0],res[0][1],res[1][1]))
print("   permanent change of the record at fixed Q: solver %.4f closed form %.4f"%(res[1][0]/res[0][0]-1,res[1][1]/res[0][1]-1))
rr=np.linspace(0,1,120)
def best(ms,gain=None):
    n=len(ms); A=np.array([i0(k*rr) for k in ms]).T; o=np.ones(len(rr)); c=np.r_[np.zeros(2*n),1]
    Au=np.vstack([np.c_[A,-A,-o],np.c_[-A,A,-o]]); b=np.r_[o,-o]
    if gain: Au=np.vstack([Au,np.r_[np.ones(2*n),0]]); b=np.r_[b,gain]
    s=linprog(c,Au,b,bounds=(0,None),method='highs'); return s.x[-1],s.x[:2*n].sum()
print("2. best worst-case fractional error for sources anywhere in a ball R=1, and total weight needed")
for ms in ([.3],[1.],[1.,2.],[1.,1.1],[1.,2.,3.],[1.,1.5,2.,2.5]):
    e,g=best(ms); print("   m R =",ms,": error %.2e  weight %.3g"%(e,g))
print("   single mass, small mR: error/(mR)^2 =",best([.3])[0]/.09,"(1/12 =",1/12,")")
print("   tower mR in [1,3], weight cap G:",[(G,float('%.2e'%best(list(np.linspace(1,3,40)),G)[0])) for G in (1,2,5,20,100)])
d=1.5
Qd=lambda t:np.where((t>0)&(t<d),(np.sin(np.pi*np.clip(t/d,0,1))**4)*8/(3*d),0.)
mm=.05
def s(r,t): g=np.exp(-(r/.05)**2/2)/((2*np.pi)**1.5*.05**3); return g*Qd(t)/mm
Er=solve(mm,s,9,3.,14,.01,True); tq=np.linspace(0,d,20001); qdd=np.gradient(Qd(tq),tq); q2=(qdd**2).sum()*(tq[1]-tq[0])
om=np.linspace(0,40,2001); ft=np.array([abs((qdd*np.exp(1j*o*tq)).sum()*(tq[1]-tq[0]))**2 for o in om]); ff=(ft*np.exp(-(om*.05)**2)).sum()/ft.sum()
print("3. longitudinal energy released by unit charge creation: solver %.2f, point formula %.2f, times source form factor %.2f"%(Er,q2/(4*np.pi*mm**2),ff*q2/(4*np.pi*mm**2)))
hbarc=1.973269804e-7
print("4. (mR)^2/6 fractional erasure, or 'screened' if mR>1")
for nm,ev in (("photon 1e-18 eV",1e-18),("graviton 2.42e-23 eV",2.42e-23)):
    lb=hbarc/ev
    print("  ",nm,"reduced wavelength %.2e m:"%lb,{k:('%.1e'%((R/lb)**2/6) if R<lb else 'screened, mR=%.1e'%(R/lb)) for k,R in (("1 m",1),("Earth radius",6.37e6),("1 au",1.496e11),("10 kpc",3.09e20),("1 Mpc",3.09e22))})
print("   graviton mass for 1% erasure at R: m = sqrt(.06) hbar c/R:",{k:'%.1e eV'%(np.sqrt(.06)*hbarc/R) for k,R in (("1 au",1.496e11),("10 kpc",3.09e20),("1 Mpc",3.09e22))})
