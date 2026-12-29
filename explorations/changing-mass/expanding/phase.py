"""How far does a clock that counts points run wrong in an expanding universe? No sprinkling here.
tau = elapsed time between two events at rest; tauV = the time that flat space would give for the same volume.
A rule that knows only the count has phase m*tauV at high density. The true phase is m*tau."""
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
pi=np.pi
def V2(a,e1,e2):   # 2D volume, comoving pair, conformal times e1<e2 : int a^2 * (width of diamond)
    c=(e1+e2)/2
    return quad(lambda e:a(e)**2*2*(e-e1),e1,c,epsrel=1e-12)[0]+quad(lambda e:a(e)**2*2*(e2-e),c,e2,epsrel=1e-12)[0]
def V4(a,e1,e2):
    c=(e1+e2)/2; f=4*pi/3
    return quad(lambda e:a(e)**4*f*(e-e1)**3,e1,c,epsrel=1e-12)[0]+quad(lambda e:a(e)**4*f*(e2-e)**3,c,e2,epsrel=1e-12)[0]
tV2=lambda V:np.sqrt(2*V); tV4=lambda V:(24*V/pi)**.25
print("1. Small-time coefficient c in tauV = tau(1 + c H^2 tau^2), H at the middle. Numerical against the paper value")
def coef(a,H,e1,e2):
    tau=quad(a,e1,e2,epsrel=1e-13)[0]
    return [(tV(V(a,e1,e2))/tau-1)/(H*tau)**2 for V,tV in((V2,tV2),(V4,tV4))]
d=.05
c=coef(lambda e:-1/e,1,-np.exp(d),-np.exp(-d));             print("  de Sitter  2D %.5f (-1/48=%.5f)   4D %.5f (-1/24=%.5f)"%(c[0],-1/48,c[1],-1/24))
e1,e2=np.sqrt(2*(.5-d)),np.sqrt(2*(.5+d)); c=coef(lambda e:e,1,e1,e2);     print("  radiation  2D %.5f (+1/48=%.5f)   4D %.5f (+1/40=%.5f)"%(c[0],1/48,c[1],1/40))
t0=2/3; e=lambda t:(3*t)**(1/3); c=coef(lambda x:x**2,1,e(t0-d),e(t0+d));  print("  matter     4D %.5f (+1/120=%.5f)"%(c[1],1/120))
print("  general 4D, Gibbons-Solodukhin: V = V_flat[1 - R tau^2/180 + R00 tau^2/30]; today (Om=.315): c = %.4f"%((-(6*(-.1575+.685)+6)/180-3*(-.1575+.685)/30)/4))
print("\n2. Long times: tauV/tau")
for x in (1,2,3,5,10,20): print("  de Sitter H tau=%4g   2D %.4f   4D %.4f"%(x,tV2(4*np.log(np.cosh(x/2)))/x, tV4(V4(lambda e:-1/e,-np.exp(x/2),-np.exp(-x/2)))/x))
for r in (2,10,100,1e4,1e8):
    a=lambda e:e; e1,e2=np.sqrt(2.),np.sqrt(2*r); print("  radiation t2/t1=%6g    2D %.4f   4D %.4f"%(r,tV2(V2(a,e1,e2))/(r-1),tV4(V4(a,e1,e2))/(r-1)))
print("\n3. Time for the phase to be 1 radian out, 4D, m|c|H^2 tau^3 = 1")
hbar=6.582e-25; EP=1.2209e19
H0=2.2e-18; m=lambda G:G/hbar
def T1(m,X): return (1/(m*X))**(1/3)
print("  electron today, c=0.0259: %.3g s = %.2f days"%(T1(m(.511e-3),.0259*H0**2),T1(m(.511e-3),.0259*H0**2)/86400))
print("  top quark mass today: %.3g s"%T1(m(172.6),.0259*H0**2))
G=6.674e-11
for n,rho in (("water, 1000 kg/m3",1000),("Earth's mean density",5514)):
    # dust: R=8 pi G rho, R00=4 pi G rho
    X=abs(-8*pi*G*rho/180+4*pi*G*rho/30)/4; print("  electron mass inside matter, %s: %.2g s, light crosses %.3g km"%(n,T1(m(.511e-3),X),T1(m(.511e-3),X)*3e5))
print("  Electroweak switch-on, T=160 GeV, g*=106.75:")
H=1.66*np.sqrt(106.75)*160**2/EP/hbar; t=1/(2*H); print("    H=%.3g /s, age t=%.3g s"%(H,t))
for n,mm in (("Higgs",125.2),("top",172.6),("electron",.511e-3)):
    s=T1(m(mm),H**2/40); print("    %-9s at its final mass: 1 rad out after %.2g s = %.2g of the age then; after one age (t to 2t) the phase is out by %.2g rad"%(n,s,s/t,
       m(mm)*t*abs(tV4(V4(lambda e:e,np.sqrt(2.),2.))-1)))
