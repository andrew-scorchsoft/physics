"""Confined 'yo-yo': two massless particles joined by a relativistic string (tension s). E=2|p|+s L fixed, c=1.
Here E=1, s=1/2, so R = half the greatest length = 1, period 2. Total stress tensor (particles+string) is conserved.
1. Identity int Lambda T = E a for ANY pure-shift Lambda=d_(mu xi_nu), and failure for Lambda = eta w.
2. Scalar outside (mean over the sphere): wave-equation solver versus retarded integral.
3. Windowed scalar record: error versus window, compared with the 4 (R/tau)^2 bound (virial theorem)."""
import numpy as np
E,s=1.,.5
def L(t):  u=np.mod(t,2.); return np.where(u<1,2*u,2*(2-u))        # 0..2
def dirn(t): return np.where(np.mod(t,2.)<1,1.,-1.)               # outward/inward velocity
P=lambda t:(E-s*L(t))/2
trace=lambda t:2*s*L(t)                                            # int(rho - p_x-p_y-p_z)
I=lambda t:s*L(t)**3/12+2*P(t)*(L(t)/2)**2                         # int rho r^2
tt=np.linspace(.05,.95,7); d=1e-4
print("virial check, (1/2) I'' - (E - int(-T)) :",np.abs((I(tt+d)-2*I(tt)+I(tt-d))/d**2/2-(E-trace(tt))).max())
print("scalar source at fixed E: min %.3f max %.3f mean %.6f"%(trace(np.linspace(0,2,2001)).min(),trace(np.linspace(0,2,2001)).max(),trace((np.arange(20000)+.5)/1e4).mean()))
# 1. covariant components xi_t, xi_z on the axis; xi_t -> -a late (xi^t=a), 0 early
a=.7; T0,T1=-3.,3.; hh=1e-5
S=lambda t:np.where(t<=T0,0,np.where(t>=T1,1,(lambda v:v**3*(10-15*v+6*v*v))(np.clip((t-T0)/(T1-T0),0,1))))
B=lambda t:np.where(abs(t)<3,(1-(t/3)**2)**3,0.)
xit=lambda t,z:-a*S(t+.4*np.sin(2*z)*B(t))+B(t)*(.5*z*z-.3*np.cos(3*z))
xiz=lambda t,z:B(t)*(.8*np.sin(z+t)+.4*z**3)
def lam(t,z):
    dt=lambda f:(f(t+hh,z)-f(t-hh,z))/(2*hh); dz=lambda f:(f(t,z+hh)-f(t,z-hh))/(2*hh)
    return dt(xit),(dt(xiz)+dz(xit))/2,dz(xiz)
def pair(l,n=6000,nz=24):
    t=T0+(np.arange(n)+.5)*(T1-T0)/n; g,w=np.polynomial.legendre.leggauss(nz); tot=0
    z=L(t)[:,None]/2*g; ltt,ltz,lzz=l(t[:,None],z); tot+=((s*ltt-s*lzz)*w).sum(1)*L(t)/2   # string T^tt=s, T^zz=-s
    for sg in (1,-1):
        zz=sg*L(t)/2; v=sg*dirn(t); ltt,ltz,lzz=l(t,zz); tot=tot+P(t)*(ltt+2*v*ltz+lzz)
    return tot.sum()*(T1-T0)/n
print("any pure shift: int Lambda T = %.7f, expected -aE = %.7f"%(pair(lam),-a*E))
def B2(t0): return lambda t,z:tuple(k*np.maximum(0,1-abs(t-t0))*np.ones_like(z) for k in (-1,0,1))
print("conformal Lambda = eta w(t), window 2R, three start phases:",[round(float(-pair(B2(p))),4) for p in (0,.5,1)],"(would be equal if it read E)")
# 2. radial wave eq for u=r*phi, box phi=-(-T), angle-averaged string source 4 pi r^2 S = 4 s theta(L/2-r)
dr=.0025; N=int(12/dr); r=(np.arange(N)+1)*dr; um=np.zeros(N); u=np.zeros(N); r0=1.5; rec=[];ts=[]
t=0.; n=int(8/dr); j=int(round(r0/dr))-1
for k in range(n):
    frac=np.clip((L(t)/2-(r-dr/2))/dr,0,1); src=s/np.pi/r*frac
    up=np.empty(N); up[1:-1]=u[2:]+u[:-2]-um[1:-1]; up[0]=u[1]-um[0]; up[-1]=0   # leapfrog dt=dr, u odd in r
    up+=dr*dr*src; um,u=u,up; t+=dr; ts.append(t); rec.append((u[j]+u[j+1])*2*np.pi)
ts=np.array(ts);rec=np.array(rec)
def mono(t,r0,n=400,m=400):                     # retarded: (1/2r')int_{t-r0-r'}^{t-r0+r'} theta dt'
    rp=(np.arange(n)+.5)/n; q=(np.arange(m)+.5)/m*2-1
    tp=t-r0+rp[:,None]*q; return (4*s*((L(tp)/2>rp[:,None])).mean(1)).mean()
sel=[int(v/dr) for v in (4.,4.5,5,5.5,6,6.5,7,7.5)]
print(" t   wave solver   retarded integral   (4 pi r phi, would be E=1 if it recorded energy)")
for i in sel: print(f"{ts[i]:5.2f} {rec[i]:9.4f} {mono(ts[i],r[j]+dr/2):12.4f}")
# 3.
print(" tau/R  worst relative error  bound 4(R/tau)^2")
for tau in (1,2,3,5,9,17,33,65):
    v=(np.arange(20000)+.5)/20000; w=np.minimum(v,1-v)*4
    er=max(abs((w*trace(p+v*tau)).mean()-E) for p in np.linspace(0,2,201)); print(f"{tau:5d} {er:14.5f} {4/tau**2:16.5f}")
