"""IIA AdS4 x KE6 with F0,F2=f2 J,F4=f4 J^2/2,F6=f6 vol: masses of the primitive transverse (1,1)-form sector.
units kappa=1 (R_mn=g_mn), L^2=2, BF: m^2 L^2>=-9/4"""
import numpy as np
from scipy.optimize import fsolve
def M(lam,m,f2,f4,f6,k=1.):
    s=np.sqrt(lam)
    A=np.array([[lam-2*k+2*f2**2+2*f4**2,-2*f2*m-2*f4*f2,-2*f4*s],[-2*f2*m-2*f4*f2,lam+m*m+f2*f2-f4*m-f6*f2,(f2-f6)*s],[-2*f4*s,(f2-f6)*s,lam]])
    return np.linalg.eigvalsh(A if lam>0 else A[:2,:2])*2
def bg(v,m0):
    f2,f4,f6=v; X0,X2,X4,X6=m0**2,3*f2*f2,3*f4*f4,f6*f6
    return [X0+X2+X4+X6-6,.5*(-3*X0-X2+X4+3*X6)-6,m0*f2+2*f2*f4+f4*f6]
rng=np.random.default_rng(0); sols=[]
for m0 in np.linspace(0,2.4,49):
    seen=set()
    for _ in range(60):
        x,inf,ier,_m=fsolve(bg,rng.normal(size=3)*2,args=(m0,),full_output=True)
        if ier==1 and max(map(abs,bg(x,m0)))<1e-9 and tuple(np.round(x,5)) not in seen:
            seen.add(tuple(np.round(x,5))); sols.append((m0,)+tuple(x))
print(len(sols),'solutions; m0 range',max(s[0] for s in sols))
f=np.sqrt(.5); print('F2,F6 only, two orientations, lam=3:',M(3,0,f,0,3*f),M(3,0,f,0,-3*f))
lams={'CP3 (k=0..3)':[ (k+2)*(k+3)/2 for k in range(4)],'flag':[0,(9-33**.5)/2,3,4,5],'Q3':[4/3]}
for n,ls in lams.items():
    w=[(min(M(l,*s)[0] for l in ls),s) for s in sols]; g=[a for a in w if a[0]>=-2.25-1e-9]
    print(n,'stable in this sector:',len(g),'of',len(w),' best',max(w,key=lambda t:t[0]),' worst',min(w,key=lambda t:t[0]))
print('window: lam below which some branch point unstable; for each lam fraction stable')
for l in (0,.5,1,4/3,(9-33**.5)/2,2,2.5,3,4): print(round(l,3),np.mean([M(l,*s)[0]>=-2.25-1e-9 for s in sols]).round(3), end=' | ')
print()
for s in sols[:: max(1,len(sols)//24)]: print(np.round(s,3),'flag adj',M((9-33**.5)/2,*s).round(3),'CP3',M(3,*s).round(3))
# lam=0 mode (every KE6 with b2>1): where along z=F2/F6 does it break the bound?
from scipy.optimize import brentq
def at(z):
    N=5+20*z+23*z*z; r0=np.sqrt((1-9*z*z))*(1+2*z); f=np.array([r0,z*np.sqrt(N),-z*np.sqrt(1-9*z*z),np.sqrt(N)])  # common factor fixed by sum=6
    f=f*np.sqrt(6/(f[0]**2+3*f[1]**2+3*f[2]**2+f[3]**2)); assert max(map(abs,bg(f[1:],f[0])))<1e-9,bg(f[1:],f[0]); return f
Z=np.linspace(-1/3,1/3,2001)
for name,l in (('lam=0',0.),('flag adjoint',(9-33**.5)/2),('quadric 5',4/3)):
    y=np.array([M(l,*at(z))[0]+2.25 for z in Z]); c=[brentq(lambda z:M(l,*at(z))[0]+2.25,Z[i],Z[i+1]) for i in range(2000) if y[i]*y[i+1]<0]
    print(name,'m2L2 at z=-1/3, 0, 1/3:',[round(M(l,*at(z))[0],4) for z in (-1/3,0,1/3)],'crosses -9/4 at z=',np.round(c,4),'min',round(y.min()-2.25,4))
