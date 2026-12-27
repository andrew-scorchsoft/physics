"""Numerical checks. Unit hyperbolic metric unless stated; canonical distance = hyperbolic/sqrt2."""
import numpy as np, mpmath as mp
from scipy.special import kn, iv
from scipy.integrate import quad
rng=np.random.default_rng(1)
z3=float(mp.zeta(3))
# 1. Eisenstein series E_{3/2} (sum over (m,n)!=0 of y^{3/2}/|m tau+n|^3)
def sig(n): return sum(1/d**2 for d in range(1,n+1) if n%d==0)
S=[0]+[sig(n) for n in range(1,40)]
def Eis(x,y):
    r=2*z3*y**1.5+2*np.pi**2/3*y**-0.5
    for n in range(1,40):
        r+=8*np.pi*np.sqrt(y)*n*S[n]*kn(1,2*np.pi*n*y)*2*np.cos(2*np.pi*n*x)
    return r
rho=(-.5,np.sqrt(3)/2)
def direct(x,y,N=1500):
    m,n=np.meshgrid(np.arange(-N,N+1),np.arange(-N,N+1)); q=(m*x+n)**2.+(m*y)**2.; q[N,N]=np.inf
    R=N*min(1,y); mask=q<=R*R
    return y**1.5*((q[mask]**-1.5).sum()+2*np.pi/y/R)
print("E(i),E(rho) Fourier",Eis(0,1),Eis(*rho),"direct",direct(0,1),direct(*rho),"E(rho)/64",Eis(*rho)/64)
h=1e-3
def lap(f,x,y): return y*y*(f(x+h,y)+f(x-h,y)+f(x,y+h)+f(x,y-h)-4*f(x,y))/h**2
print("Lap E/E at 3 pts",[lap(Eis,x,y)/Eis(x,y) for x,y in[(.1,1.2),(.33,1),(.5,2.)]])
def slope(f,x,y): 
    return y*np.hypot(f(x+h,y)-f(x-h,y),f(x,y+h)-f(x,y-h))/2/h/f(x,y)
best=0;C=0;mn=9
for x in np.linspace(-.5,.5,41):
    y0=np.sqrt(1-x*x)
    for y in y0*np.exp(np.linspace(0,5,120)):
        e=Eis(x,y); best=max(best,slope(Eis,x,y)); C=max(C,e/(2*z3*y**1.5)); mn=min(mn,e)
print("IIB: max |grad log E| on F, y<150:",best,"(<1.5); sup E/(2zeta3 y^1.5)=",C,"C^(1/6)=",C**(1/6),"min E",mn)
# 2. random positive superpositions in H2 (D=10) : slope <=3/2, spherical mean
def P(x,y,xi): return y*(1+xi**2)/((x-xi)**2+y*y)
mx=0
for t in range(300):
    n=rng.integers(1,6); xi=rng.standard_cauchy(n); w=rng.exponential(size=n)*10.**rng.uniform(-3,3,n)
    f=lambda x,y:(w*P(x,y,xi)**1.5).sum()
    mx=max(mx,slope(f,rng.normal()*3,np.exp(rng.normal())))
print("D=10 random measures max slope",mx)
def P12(r): return quad(lambda t:(np.cosh(r)+np.sinh(r)*np.cos(t))**.5,0,np.pi)[0]/np.pi
xi=rng.standard_cauchy(4);w=rng.exponential(size=4)
f=lambda x,y:(w*P(x,y,xi)**1.5).sum()
for r in(1.,3.,6.):
    th=np.linspace(0,2*np.pi,200001)[:-1]
    d=np.tanh(r/2)*np.exp(1j*th); z=1j*(1+d)/(1-d)
    v=sum(wi*P(z.real,z.imag,x)**1.5 for wi,x in zip(w,xi))
    print("r",r,"mean/E(i)",v.mean()/f(0,1),"P_1/2(cosh r)",P12(r),"max/E(i)",v.max()/f(0,1), "P12/e^{r/2}",P12(r)/np.exp(r/2))
# 3. D=9 operator L=(7/4)(nu d)^2+(1/2)nu d + Lap, eigenvalue 6/7
s=np.linspace(.5,.5+np.sqrt(8/7),200001); arg=8/7-(s-.5)**2; arg=np.clip(arg,0,None)
ks=np.concatenate([-1/7+np.sqrt(4/7*arg),-1/7-np.sqrt(4/7*arg)]); ss=np.concatenate([s,s])
n2=7/4*ks**2+ss**2; i=n2.argmax()
can=lambda v: np.sqrt(2*v)/6
print("D=9 max slope: s,k",ss[i],ks[i],"canonical",can(n2[i]),"1/sqrt7",7**-.5)
g=7/4*ks**2+np.clip(ss-1,0,None)**2; i=g.argmin()
print("D=9 min guaranteed rate, operator only: s,k",ss[i],ks[i],can(g[i]),"1/(3sqrt7)",1/3/7**.5,"SSDC 1/sqrt56",56**-.5)
print("  full susy: ",can(7/4*(3/7)**2+.25),can(7/4*(4/7)**2),"sqrt(2/63)",(2/63)**.5)
m=ss>=1; g=np.where(ss>1+1e-4,n2,7/4*ks**2)[m]; print("  finite area, operator only min",can(g.min()))
print("D=10: max",can(2.25),8**-.5,"guaranteed",can(.25),72**-.5)
# random D=9 superpositions
mx=0
for t in range(500):
    n=rng.integers(1,6); j=rng.integers(0,len(ks),n); xi=rng.standard_cauchy(n); w=rng.exponential(size=n)
    x,y=rng.normal()*2,np.exp(rng.normal()); e=w*P(x,y,xi)**ss[j]
    gx=(e*ss[j]*(-2*(x-xi)/((x-xi)**2+y*y))*y).sum(); gy=(e*ss[j]*(1-2*y*y/((x-xi)**2+y*y))).sum(); gn=(e*ks[j]).sum()*np.sqrt(7)/2
    mx=max(mx,np.sqrt(gx**2+gy**2+gn**2)/e.sum())
print("D=9 random max slope",mx,"bound",3*np.sqrt(2/7))
# 4. growing SL2Z-invariant solution: Poincare series of sqrt(y) I_1(2 pi y) cos(2 pi x)
from math import gcd
def F(x,y,N=60):
    tot=0; z=complex(x,y)
    for c in range(0,N+1):
        for d in range(-N*2,2*N+1):
            if gcd(c,abs(d))!=1 or (c==0 and d!=1): continue
            q=abs(c*z+d)**2; Y=y/q
            if c==0: X=x
            else:
                a=pow(d,-1,c) if c>1 else 0
                X=(a/c)-(c*x+d)/(c*q)
            tot+=np.sqrt(Y)*iv(1,2*np.pi*Y)*np.cos(2*np.pi*X)
    return tot
print("non-moderate solution F: at x=0,.5 y=1.5",F(0,1.5),F(.5,1.5)," S-invariance",F(.2,1.3),F(-.2/(.04+1.69),1.3/(.04+1.69)))
for y in(1,1.5,2,3): print("  y",y,"min over x of E+1e-3F:",Eis(.5,y)+1e-3*F(.5,y))
# 5. two cusps, Gamma_0(2): Eisenstein series at infinity decays at cusp 0
def E2inf(x,y,N=400):
    c=np.arange(0,N+1)*2; d=np.arange(-N*2,2*N+1); cc,dd=np.meshgrid(c,d); g=np.gcd(cc,np.abs(dd))==1
    g&=~((cc==0)&(dd!=1)); return ((y/((cc*x+dd)**2+(cc*y)**2))**1.5)[g].sum()
print("Gamma_0(2) E_inf near cusp 0 (z=i/(2Y)): Y, E, E*Y^.5",[(Y,E2inf(0,1/(2*Y)),E2inf(0,1/(2*Y))*Y**.5) for Y in(2,4,8,16)])
# 6. D=7: Epstein zeta of rank 5 at s=3/2 (analytic continuation) and D=8 pieces
def epstein(Q,s,R=4):
    n=len(Q); Qi=np.linalg.inv(Q); det=np.linalg.det(Q); assert abs(det-1)<1e-9
    def part(A,a):
        B=np.sqrt(9*np.diag(np.linalg.inv(A))).astype(int)  # |v_i|<=sqrt(9 (A^-1)_ii)
        v=np.stack(np.meshgrid(*[np.arange(-b,b+1) for b in B]),-1).reshape(-1,n); v=v[(v!=0).any(1)]
        q=np.einsum('ij,jk,ik->i',v,A,v); q=np.round(q[q<9],9); u,c=np.unique(q,return_counts=True)
        return sum(ci*mp.gammainc(a,mp.pi*ui)/(mp.pi*ui)**a for ui,ci in zip(u,c))
    return float((part(Q,s)+part(Qi,n/2-s)-1/mp.mpf(s)-1/mp.mpf(n/2-s))*mp.pi**s/mp.gamma(s))
print("check rank2 s=3/2 at i:",epstein(np.eye(2),1.5),"9.03")
print("check rank5 s=7/2 Z^5 vs direct")
v=np.stack(np.meshgrid(*[np.arange(-9,10)]*5),-1).reshape(-1,5);q=(v**2).sum(1).astype(float);q=q[(q>0)&(q<=81)]
print("  ",epstein(np.eye(5),3.5),(q**-3.5).sum()+8*np.pi**2/3*81**-1/2)
A5=2*np.eye(5)-np.eye(5,k=1)-np.eye(5,k=-1); D5=A5.copy(); D5[3,4]=D5[4,3]=0;D5[2,4]=D5[4,2]=-1
for nme,Q in(("Z5",np.eye(5)),("A5",A5),("D5",D5)):
    Q=Q/np.linalg.det(Q)**.2; print("D=7 E_{3/2} at",nme,epstein(Q,1.5))
for a in(1,1.5,2,3): 
    d=np.array([a**-4]+[a]*4,float); print("  along diag(a^-4,a,a,a,a) a=",a,epstein(np.diag(d),1.5))
