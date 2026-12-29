"""Electromagnetic warm-up. Units eps0=c=hbar=q=1. Temporal gauge, no direct A-B term.
Lab A applies the gauge-invariant controlled Wilson line exp(i Z_A * integral J_A.A), lab B likewise,
at time 0, and both undo it at time t.  All fields are linear, so the entangling phase is exact:
   theta(t) = J_A . [sin(Omega t)/Omega] . J_B ,   Omega^2 = curl curl (c-number commutator [L_A(t),L_B(0)]/i).
State ends as exp(-i theta Z_A Z_B) (times local phases/decoherence).
Methods: (1) spectral, (2) leapfrog of E,B on a staggered Yee lattice (independent discretisation).
Also: magnetic term switched off (abelian field algebra {E}); and the reduced Coulomb value t*J_A.P_L.J_B."""
import numpy as np, scipy.fft as sf
N=96; s=1.6; d=30
x=np.arange(N)-N//2
def blob(cx):
    g=lambda u:np.exp(-u**2/(2*s*s))
    f=g(x-cx)[:,None,None]*g(x)[None,:,None]*g(x)[None,None,:]
    return f/f.sum()
JA,JB=blob(-d//2),blob(d-d//2)          # dipole-moment change along z, unit size
print("overlap J_A.J_B =",(JA*JB).sum())
fft=lambda a:sf.fftn(a,workers=4); 
k=2*np.pi*np.fft.fftfreq(N); KX,KY,KZ=np.meshgrid(k,k,k,indexing='ij'); K2=KX**2+KY**2+KZ**2; K=np.sqrt(K2)
W=(np.conj(fft(JA))*fft(JB)).real/N**3; K2s=np.where(K2==0,1,K2)
PL=np.where(K2==0,0,KZ**2/K2s)
VC=(W*PL).sum(); print("reduced Coulomb rate V_dd: grid",VC,"  infinite-space point dipoles",1/(4*np.pi*d**3))
VI=1/(4*np.pi*d**3)
def th(t): return (W*(PL*t+(1-PL)*np.where(K==0,t,np.sin(K*t)/np.where(K==0,1,K)))).sum()
# method 2: Yee.  a''=-curl curl a with a(0)=0, a'(0)=J_B ; theta=J_A.a(t)
dt=0.5; a=[np.zeros((N,)*3) for _ in range(3)]; v=[np.zeros((N,)*3) for _ in range(3)]; v[2]=JB.copy()
fd=lambda f,ax:np.roll(f,-1,ax)-f
bd=lambda f,ax:f-np.roll(f,1,ax)
def cc(a):
    b=[fd(a[2],1)-fd(a[1],2),fd(a[0],2)-fd(a[2],0),fd(a[1],0)-fd(a[0],1)]
    return [bd(b[2],1)-bd(b[1],2),bd(b[0],2)-bd(b[2],0),bd(b[1],0)-bd(b[0],1)]
yee={}
f=cc(a); 
for n in range(1,121):
    for i in range(3): v[i]-=.5*dt*f[i]; a[i]+=dt*v[i]
    f=cc(a)
    for i in range(3): v[i]-=.5*dt*f[i]
    if n%10==0: yee[n*dt]=(JA*a[2]).sum()
print(" t   t/d   theta/(t V_inf)  spectral    Yee       B^2 switched off")
for t in [5,10,15,20,25,30,35,40,45,50,55,60]:
    print(f"{t:3d} {t/d:5.2f}  {th(t)/(t*VI):16.6f} {yee[t]/(t*VI):12.6f}  {(JA*JB).sum()*t/(t*VC):.1e}")
