"""Referee 3: independent recomputation of the headline factor. Written without reading the authors' scripts.
Inputs only: arXiv 2507.21211 (main + SI), 2608.23477 (7.5e-10, 2.6e-10 at 25 Hz), 2605.05375 (rate, bound, alpha>=3beta)."""
import os; os.environ["OPENBLAS_NUM_THREADS"]="1"
import numpy as np
from scipy.special import jv, iv, sici, spherical_jn
from scipy.integrate import quad
from scipy.optimize import brentq
G,c,h,hb=6.6743e-11,299792458.,6.62607015e-34,1.054571817e-34
kDa=1.66053907e-24; e0=8.8541878128e-12; me=9.1093837e-31
L,d,lam=0.983,133e-9,266e-9; H0=67.9e3/3.0856776e22
P1,P2,P3=.062,.0152,.068; w1,w2=620e-6,575e-6
def ialpha(Om,f=25.): return 12*np.pi**2*Om*(H0/(2*np.pi*f))**3
U,LU=ialpha(7.5e-10),ialpha(2.6e-10)
def R(M,rho): return (3*M/(4*np.pi*rho))**(1/3)
def smax(M,v): return h*L/(M*v*d)
K=8*np.pi**2*G**2/c**3
def E1(M,v,rho=980.):   # exponent per unit (alpha-beta), eq. (E)
    f=np.clip(1-2*R(M,rho)/smax(M,v),0,None); V=M/rho
    return 2*K*M*M/V*(2*L/v)*f
# exact uniform ball: overlap of two equal balls at separation s
def E1ball(M,v,rho=980.):
    r=R(M,rho); sm=smax(M,v); s=np.linspace(0,sm,4001); x=np.minimum(s/(2*r),1)
    ov=1-1.5*x+.5*x**3
    return 2*K*M*rho*(2*L/v)*np.trapezoid(1-ov,s)/sm
def Tcoef(M,v,a45=4.5):
    m=M/kDa; sig=np.maximum(.537*m-1.5,1e-9)*1e-20; N=M/(22.98977*1e-3*kDa)
    al=-4*np.pi*e0*a45*1e-30*N; xi=L*h/(M*v*d*d)
    n0=lambda P,w:8*sig*P*lam/(np.sqrt(2*np.pi)*h*c*w*v)
    phi=np.sqrt(8/np.pi)*al*P2/(hb*c*e0*w2*v)
    a,b,cc=n0(P1,w1),n0(P2,w2),n0(P3,w2)
    zi=b/2*np.cos(np.pi*xi); zc=phi*np.sin(np.pi*xi)
    # B_2 = e^{-n/2} (zc-zi)/(zc+zi) J_2(sqrt(zc^2-zi^2)); J_2 even so complex sqrt is safe
    q=np.emath.sqrt(zc**2-zi**2+0j); B2=(np.exp(-b/2)*(zc-zi)/(zc+zi)*jv(2,q)).real
    S1=np.exp(-a/2)*iv(1,a/2)*B2*np.exp(-cc/2)*iv(1,cc/2)
    S0=np.exp(-a/2)*iv(0,a/2)*np.exp(-b/2)*iv(0,b/2)*np.exp(-cc/2)*iv(0,cc/2)
    return S1,S0
z=np.linspace(1e-6,9,3000)
def mmmexp(M,v,rho=980.,tau=2.84e15,lq=10e-9):  # -ln R_1 of the paper's eq. (Rell)
    r=R(M,rho); sq=hb/lq; x=smax(M,v)*z/lq   # d sq L/(hb L_T)=smax*2pi/... see note
    x=d*sq*L/(hb*(M*v*d*d/h))*z
    f=1-sici(x)[0]/x
    I=np.trapezoid(np.exp(-z*z/2)*spherical_jn(1,r*z/lq)**2*f,z)
    return 2*np.sqrt(2/np.pi)*(3*hb*M/(r*sq*me))**2*L/(v*tau)*I
fac=lambda x:(2/3)/x/U
if __name__=="__main__":
    M0=172*kDa
    print("1/alpha limits %.3g %.3g ; H0 %.3g"%(U,LU,H0)); print("R %.3g nm smax %.4g nm, T %.4g ms, frac %.3f"%(R(M0,980)*1e9,smax(M0,160)*1e9,2*L/160*1e3,1-2*R(M0,980)/smax(M0,160)))
    e=mmmexp(M0,160.); print("MMM exponent at mean cluster",e)
    # noise strength needed: alpha-beta<=x -> 1/alpha >= (2/3)/x
    print("mean cluster factor",fac(e/E1(M0,160.)), "exact ball",fac(e/E1ball(M0,160.)))
    S1,S0=Tcoef(M0,160.); print("unscaled contrast at mean",2*abs(S1)/S0)
    def beam(mlo=143,mhi=197,sv=10.,rho=980.,shape=0,target=None,w=True,mfix=None,func=E1,vm=160.):
        m=np.linspace(mlo,mhi,41); v=vm+sv*np.linspace(-3,3,31); wt=np.exp(-((v-vm)/sv)**2/2)
        MM,VV=np.meshgrid(m*kDa,v,indexing="ij"); W=wt[None,:]*(np.ones(len(m))*(1+shape*(m-170)/27.))[:,None]
        s1,s0=Tcoef(MM,VV); 
        if not w: s1=np.ones_like(s1); 
        A=W*s1
        ex=np.vectorize(func)(MM,VV,rho); mm=np.vectorize(mmmexp)(MM,VV,rho)
        t=(A*np.exp(-mm)).sum()/A.sum() if target is None else target
        g=lambda lx:(A*np.exp(-np.exp(lx)*ex)).sum()/A.sum()-t
        x=np.exp(brentq(g,np.log(1e60),np.log(1e68)))
        V=2*abs(A.sum())/(W*s0).sum()
        return fac(x),-np.log(t),V,2*abs((W*s1*np.exp(-mm)).sum())/(W*s0).sum()
    print("beam avg (factor, -ln t, V unscaled, V at MMM limit):")
    for k,kw in {"base":{}, "target e^-0.34":dict(target=np.exp(-.34)),"sv=4.25 (FWHM 10)":dict(sv=4.25),"sv=11":dict(sv=11.2),"rho*.95":dict(rho=931.),"rho*1.05":dict(rho=1029.),
      "tilt up":dict(shape=.5),"unweighted":dict(w=False),"exact ball":dict(func=E1ball)}.items():
        r=beam(**kw); print("  %-20s %.0f  log-uni %.0f  -lnt %.3f V %.3f Vlim %.3f"%(k,r[0],r[0]*U/LU,*r[1:]))
    for m in(143,197): print("all at",m,fac(mmmexp(m*kDa,160.)/E1(m*kDa,160.)),"target .34 ->",fac(.34/E1(m*kDa,160.)))
    # what a looser reading of the data would give
    for t in (.78,.5,.3,.1,.04): print("allowed fringe factor",t,"->",round(beam(target=t)[0]))
    # model-free check
    print("--- model-free")
    m=np.linspace(143,197,109)*kDa
    for vmax in(160,170,180,190,200):
        v=np.linspace(110,vmax,181); MM,VV=np.meshgrid(m,v); print(" vmax",vmax,"min factor (4%%): %.1f"%fac(np.log(1/.04)/E1(MM,VV).min()), "with 5%%: %.1f"%fac(np.log(1/.05)/E1(MM,VV).min()))
    keep=(.66-.18)/2
    for mmax in(800,1000,1100,1200):
        for vmax in(160,170,180):
            m=np.linspace(400,mmax,301)*kDa; v=np.linspace(110,vmax,121); MM,VV=np.meshgrid(m,v)
            E=E1(MM,VV); i=np.unravel_index(E.argmin(),E.shape)
            print(" high mass mmax",mmax,"vmax",vmax,"keep %.2f factor %.1f at m=%.0f"%(keep,fac(np.log(1/keep)/E.min()) if E.min()>0 else 0,MM[i]/kDa))
    # 1 MDa at 25 m/s, 2025 volume left as author's; bound:
    M=1e3*kDa; print("1 MDa 25 m/s: smax %.0f nm bound factor %.3g"%(smax(M,25)*1e9,fac(.34/E1(M,25.))))
    # small-volume rows
    X=lambda V:fac(.34/(2*K*M0**2/V*(2*L/160)))
    print("point nuclei r=1e-15*3.4? : N nuclei",)
    N=172e3/22.99
    for r in(1.0e-15,1.2e-15*23**(1/3)): print("  r=%.2g fm factor %.2g"%(r*1e15,fac(.34/(2*K*N*(22.99*1e-3*kDa)**2/(4/3*np.pi*r**3)*(2*L/160)))))
    s=smax(M0,160); D=2*R(M0,980)
    print("  2022 D*D*s: %.3g ; 2025 s^3 with action's factors %.3g (left %.3g)"%(X(D*D*s),X(s**3),1/X(s**3)))
    print("speed spread of 172 kDa held to nucleus 1e-15 m: %.3g ; to 8nm %.3g"%(hb/(2*1e-15*M0),hb/(2*8e-9*M0)))
    print("--- model-free check, letting the fastest tail (10 m/s sigma) carry a full contrast of 2")
    from math import erf,sqrt
    F=[]
    for vc in np.arange(180,205,2.5):
        eps=.5*(1-erf((vc-160)/10/sqrt(2))); k=(.04-eps)/(1-eps); F.append((fac(np.log(1/k)/min(E1(x*kDa,vc) for x in np.linspace(143,197,55))),vc))
    print("  best cut: factor %.0f at %.0f m/s"%max(F))
    print("--- if 'spread' is the 107 nm gap, not the 133 nm grating period:")
    for nm,s in(("133 nm",133e-9),("107 nm",smax(M0,160))):
        base=fac(mmmexp(M0,160.)/(2*K*M0**2/s**3*2*L/160)); N23=(M0/(22.98977*kDa*1e-3))**(2/3)
        pr=base*2*N23/(2*8*np.pi**2*2/3); print("  %s: 2022 volume short by %.0f; 2025 volume %.1f left; 2025 as printed %.2f to %.1f left"%(nm,fac(mmmexp(M0,160.)/(2*K*M0**2/(D*D*s)*2*L/160)),1/base,1/pr,4/pr))
