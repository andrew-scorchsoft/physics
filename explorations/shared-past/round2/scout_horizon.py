"""Checks for SCOUT-HORIZON.md. Units hbar=c=1, Heaviside-Lorentz charge unless stated. About 10 s."""
import numpy as np
from scipy.integrate import quad
from numpy.polynomial.legendre import leggauss, Legendre
pi=np.pi
print("== 1. Floor for a horizon with one thermal scale H (de Sitter centre, Rindler a=H)")
f1=lambda x: np.tanh(pi*x)/(x*(x*x+1)) if x else pi
f2=lambda x: np.tanh(pi*x)/(x*(x*x+1)*(x*x+4)) if x else pi/4
J1=2*quad(f1,0,np.inf)[0]; J2=2*quad(f2,0,np.inf)[0]
print("J1 (4)   ",J1," J2 (8/9) ",J2)
# N=int dw/2pi W|p|^2, W=(1/6pi) w(w^2+H^2)coth(pi w/H); N_min=1/int dw/2pi 1/W
kE=1/(6*pi*J1/(2*pi)); kG=1/(5*J2/(2*pi))
print("EM  N_min = %.6f p^2H^2   (1/12=%.6f)"%(kE,1/12)); print("GR  N_min = %.6f G QijQij H^4 (9pi/20=%.6f)"%(kG,9*pi/20))
print("slope check: W(0) EM = H^3/(6 pi^2): %.6f %.6f"%(1/(6*pi)*1e-6*(1)/np.tanh(pi*1e-6),1/(6*pi**2)))

print("== 2. Second method: trial histories p(t), p(0)=1, all must lie above the floor")
def cost(p,t,W):
    dt=t[1]-t[0]; P=np.fft.rfft(p)*dt; w=2*pi*np.fft.rfftfreq(len(t),dt); w[0]=1e-9
    return 2*np.sum(W(w)*abs(P)**2)*(w[1]-0)/(2*pi)-W(w[0])*abs(P[0])**2*w[1]/(2*pi)
WE=lambda w: w*(w*w+1)/np.tanh(pi*w)/(6*pi); WG=lambda w: w*(w*w+1)*(w*w+4)/np.tanh(pi*w)/5
WF=lambda w: w**3/(6*pi); WFG=lambda w: w**5/5
t=np.linspace(-200,200,2**17,endpoint=False)
b1=lambda s:min((cost(np.exp(-(t/s0)**2/2),t,s),s0) for s0 in np.geomspace(.2,20,60))
print("best Gaussian pulse   EM N/(p^2H^2)=%.4f at width %.2f ; GR %.4f at width %.2f"%(*b1(WE),*b1(WG)))
# Conformal image: worldline time tau -> t'=(2/H)tanh(H tau/2), a flat observer living 4/H. Optimum there is the
# Green function of (-Laplacian)^{3/2} on (-1,1) at 0: g=r-(1-r^2)artanh(r), r=sqrt(1-y^2)=sech(tau/2). p=g/(dt'/dtau)=g cosh^2(tau/2)
r=1/np.cosh(np.clip(t/2,-300,300)); y=np.abs(np.tanh(t/2))
g=np.where(r<.02,2/3*r**3+2/15*r**5,r-y*y*np.log((1+r)/np.maximum(y,1e-300))); p=np.where(r>0,g/np.maximum(r,1e-100)**2,0)
print("optimal history from the finite-lifetime map: EM N=%.5f (floor 0.08333), p at H tau=2,5,10: %s"%(cost(p,t,WE),np.interp([2,5,10],t,p)))
print("dwell: least N if the separation is held at full value for a time T (convex minimisation)")
w=np.linspace(1e-4,4000,2000001); dw=w[1]-w[0]
for T in (0,1,2,4,8,16):
    n=max(1,int(8*T)+1); s=np.linspace(0,T,n); d=np.array([2*np.sum(np.cos(w*x)/WE(w))*dw/(2*pi) for x in s]) if n>1 else np.array([12.])
    Kk=d[abs(np.arange(n)[:,None]-np.arange(n))]; print("   HT=%4.0f  N/(p^2H^2)=%.4f   minus slope*T: %.4f"%(T,np.ones(n)@np.linalg.solve(Kk,np.ones(n)),np.ones(n)@np.linalg.solve(Kk,np.ones(n))-T/(6*pi**2)))

print("== 3. Flat space with total duration T: floor 4p^2/3T^2 and (576pi/5) G Q^2/T^4")
for a,W,ex,name in((3/2,WF,4/3,'EM'),(5/2,WFG,576*pi/5,'GR')):
    n=1200; T=1.0; X=(np.arange(1,n)/n-.5)*T       # Ritz: (1-4x^2)^a * even polynomials
    K=14; tt=np.linspace(-4,4,2**18,endpoint=False); q=np.clip(1-4*tt**2,0,None)
    B=[q**a*(2*tt)**(2*k) for k in range(K)]; dt=tt[1]-tt[0]; w=2*pi*np.fft.rfftfreq(len(tt),dt); F=[np.fft.rfft(b)*dt for b in B]; w0=np.maximum(w,1e-12)
    M=np.array([[2*np.sum(W(w0)*(F[i]*F[j].conj()).real)*w[1]/(2*pi) for j in range(K)] for i in range(K)])
    v=np.zeros(K); v[0]=1; print(name,"Ritz upper value %.4f  exact %.4f"%(1/(v@np.linalg.pinv(M,rcond=1e-13)@v),ex))
print("equal to the horizon floor at H T =",(4/3*12)**.5,(576*pi/5*20/(9*pi))**.25)

print("== 4. Schwarzschild: DSW rate / Rindler rate at the same proper acceleration (EM)")
M=1.; mu,wt=leggauss(400)
def Eh(r0,mu):   # -d(phi)/dr at r=2M, Copson-Linet, neutral hole, q=1 Gaussian
    h=1e-4
    def ph(r):
        D=np.sqrt((r-M)**2+(r0-M)**2-2*(r-M)*(r0-M)*mu-M*M*(1-mu*mu)); return (((r-M)*(r0-M)-M*M*mu)/D+M)/(r*r0)
    return -(ph(2*M+h)-ph(2*M-h))/(2*h)
def modes(r0,K=120):
    E=Eh(r0,mu); return np.array([(2*l+1)/2*np.sum(wt*E*Legendre.basis(l)(mu)) for l in range(K)])
print("flux through hole (0):",modes(6.)[0], " far l=1 field r0=1000: e1*r0^2 (-1):",modes(1000.)[1]*1e6, "dE/dr0*r0^3 (2):",(modes(1000.5)[1]-modes(999.5)[1])*1e9)
for r0 in (2.2,2.5,3,4,6,10,30,100,1000):
    f=1-2*M/r0; a=M/r0**2/np.sqrt(f); l=np.arange(1,120); e=modes(r0)[1:]; h=1e-3*(r0-2); de=(modes(r0+h)[1:]-modes(r0-h)[1:])/(2*h)
    Ct=(1/r0**2)*(2*M)**4/(2*pi)*np.sum(e**2/(2*l+1)); Cr=f*(2*M)**4/pi*np.sum(de**2/((2*l+1)*l*(l+1)))
    R=2/(3*pi)*a**3; print("r0/M=%7.1f transverse %.5f radial %.5f"%(r0,Ct/4/np.sqrt(f)/R,Cr/4/np.sqrt(f)/R))
GW=lambda r0:4*M*M/(3*pi*r0**5)*(2*M*(3*r0-5*M)/(r0-2*M)+3*(r0-2*M)*np.log(1-2*M/r0))
r0=6.;f=1-2/r0;h=1e-3;de=(modes(r0+h)[1:]-modes(r0-h)[1:])/(2*h); print("radial C against Gralla-Wei a=0 closed form at 6M: %.8f %.8f"%(f*16/pi*np.sum(de**2/((2*l+1)*l*(l+1))),GW(r0)))
print("Legendre sums behind the exact equality, S_s=sum_{l>=s}(2l+1)[d^s Q_l/dz^s]^2 (z^2-1)^{2s+1}; expect 1, 4/3, 64/5")
import mpmath as mp
mp.mp.dps=40
for z in (1.3,2.,5.):
    z=mp.mpf(z); Lm=int(60/mp.acosh(z))+10; out=[]
    Pl=lambda l,s: mp.quad(lambda x: mp.legendre(l,x)*mp.factorial(s)*(-1)**s/(z-x)**(s+1)/2,[-1,0,1])
    # sum over all l by Parseval, minus l<s
    for s_ in (0,1,2):
        tot=mp.quad(lambda x: mp.factorial(s_)**2/(z-x)**(2*s_+2)/2,[-1,0,1])-sum((2*l_+1)*Pl(l_,s_)**2 for l_ in range(s_)); out.append(float(tot*(z*z-1)**(2*s_+1)))
    print("   z=%.1f"%z,out)
s0=1/pi; kB=1/(6*s0**(-2/3)*2*pi/(3*3**.5)); print("far hole, transverse: N_min=%.4f p^2 g^2 (Rindler 0.0833)"%kB)

print("== 5. Real numbers (SI)")
c=2.99792458e8;G=6.6743e-11;hb=1.054571817e-34;al=1/137.035999;Ms=1.98892e30;yr=3.15576e7;AU=1.495978707e11;mP=(hb*c/G)**.5
DSW=lambda b,m:(1/(4*pi*al))*b**6*c**5/((G*m)**3)*c**0/(1.0)/(c**0)
rg=G*Ms/c**2
TD=lambda b,d=1.:b**6/(4*pi*al*rg**3*d**2*c)
print("DSW formula, electron, 1 m, 1 au from solar-mass hole: %.1e yr (paper 1e43)"%(TD(AU)/yr)," at b=6GM/c^2: %.2e s = %.0f days (paper: ~5 minutes)"%(TD(6*rg),TD(6*rg)/86400))
TG=lambda b,m,d:hb*c**10*b**10/(G**6*Ms**5*m**2*d**4); print("DSW gravity, Earth, own radius, 1 au: %.1e s (paper 1e-5)"%TG(AU,5.972e24,6.371e6))
H=67.4e3/3.0857e22*.685**.5; RH=c/H
print("R_H=%.3e m, 4/H = %.1f Gyr"%(RH,4/H/yr/1e9))
print("de Sitter EM floor: N=(pi/3)alpha n^2 (d/R_H)^2; at d=R_H n=1: %.4f; N=2 needs n=%.1f"%(pi/3*al,(2/(pi/3*al))**.5))
Qc=(2*20/(9*pi))**.5*mP*RH**2; print("gravity: N=2 at (QijQij)^1/2 = %.2e kg m^2"%Qc)
for nm,m,d in(("1 kg, 1 m",1,1),("Earth, own radius",5.972e24,6.371e6),("Sun, own radius",Ms,6.957e8),("Earth, 1 au",5.972e24,AU)):
    N=9*pi/20*(2/3)*(m*d*d/(mP*RH**2))**2; print("   %-18s N_min=%.1e, largest gap exp(-N/2)=%.6g"%(nm,N,np.exp(-N/2)))
g=9.81; print("electron, 1 m, lab with a=9.81: Rindler floor N=%.1e, held-rate time %.1e yr"%(4*pi*al*(g/c**2)**2/12,1/(4*pi*al*(g/c**2)**3*c/(6*pi**2))/yr))

print("== 6. Many alternatives: a horizon that resolves the span need not resolve the sign class")
for N1 in(.05,.5):
    m=16; i=np.arange(m); K=np.exp(-N1*(i[:,None]-i)**2/2)
    for nm,z in(("halves",np.where(i<m//2,1,-1)),("alternating",(-1)**i)):
        S=K[np.ix_(z>0,z<0)]; print("N per step %.2f, end-to-end N %.1f, %-11s gap %.4f"%(N1,N1*225,nm,2/m*np.linalg.svd(S,compute_uv=0).sum()))
