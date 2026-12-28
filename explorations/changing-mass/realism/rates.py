"""Growth rates and clocks. Everything in Planck units first (density 1/l^4, l = Planck length), then seconds.
A. Scalar, mass inserted as -m^2/rho at each point (Johnston's D=4 link sum), leading order at small m*l.
   Renewal: M = F + (m^4/rho) F*M, F = mean square of one free hop = rho/(24 pi^2) exp(-rho V).
   Near the cone F acts as c*delta(tau^2), so  Box M = s^2 M,  s^2 = (m^4/rho) 4pi Int tau F dtau.
B. Same but D=2, exact (Gravity 13, Theorem 1).
C. Spin-1/2 toy (this report): hop = slash-derivative of the mean scalar hop, mass inserted as m/rho.
"""
import mpmath as mp
mp.mp.dps=20
pi=mp.pi
# --- A
full=4*pi*mp.quad(lambda t:t/(24*pi**2)*mp.exp(-pi*t**4/24),[0,1,3,10])      # count noise + position noise
posn=4*pi*mp.quad(lambda t:t/(24*pi**2)*mp.exp(-2*pi*t**4/24),[0,1,3,10])    # position noise only
print("4D scalar: mean-square rate s = %.5f m^2 l (all noise), %.5f (position noise only); rms rate %.5f"%(mp.sqrt(full),mp.sqrt(posn),mp.sqrt(full)/2))
s4=mp.sqrt(full)
def exact(m):   # root of (m^4) (4pi/s) Int tau^2 K1(s tau) F dtau = 1, still leading order in the hop
    f=lambda s:m**4*4*pi/s*mp.quad(lambda t:t**2*mp.besselk(1,s*t)*mp.exp(-pi*t**4/24)/(24*pi**2),[0,1,3,8])-1
    return mp.findroot(f,s4*m**2)
for m in (1e-3,.1,.3): print("   m l=%g: s/(m^2 l)=%.5f ; averaged link field's own growing mode, (sqrt6/4) m^3 l^2 -> rms-rate ratio %.3f"%(m,exact(m)/m**2,(mp.sqrt(6)/4*m**3)/(s4/2*m**2)))
# --- C
b=pi/24; c0=4*b**1.5/(2*pi*mp.sqrt(pi))                                     # hop of dirac4d.py
I=mp.quad(lambda S:(4*c0*(S-b*S**3)*mp.exp(-b*S**2))**2,[0,2,20])           # Int K^2 d(tau^2), K=2 dG0/d(tau^2)
sD=(24*pi*I)**.25
print("4D spin-1/2 toy: s = %.4f sqrt(m/l), rms %.4f ;  2D toy: s = m/sqrt2, rms %.4f m, any density"%(sD,sD/2,1/mp.sqrt(8)))
tP=mp.mpf('5.391e-44'); lP=mp.mpf('1.616e-35'); EP=mp.mpf('1.2209e19')
yr=3.156e7; age=13.8e9*yr
def sm(x):
    x=float(x)
    return "%.2g s"%x + (" (%.2g min)"%(x/60) if 60<x<7200 else " (%.2g yr)"%(x/yr) if x>1e6 else "")
print("\nRMS e-fold; time for noise = signal, detector and source blurred over one Compton length, exp(sT)=(L/l)^3 (derived in REPORT)")
for n,mG in (("electron",.511e-3),("pion mass",.13957),("Higgs",125.2),("top mass",172.6)):
    m=mG/EP; s=s4*m**2/tP; L=1/m
    print("%-10s m=%8.3g GeV  scalar rms e-fold %-22s noise=signal %-22s | spin-1/2 toy rms e-fold %-10s | 2nd order averaged mode %s"%(n,mG,sm(2/s),sm(3*mp.log(L)/s),sm(2*mp.sqrt(1/m)/sD*tP),sm(tP/(mp.sqrt(6)/4*m**3))))
    print("           age/rms e-fold = %.2g"%(age*s/2),end='')
    for R,nm in ((mp.mpf('1e-3'),"1 mm"),(1,"1 m")):
        print(" ; blurred over %s: %s"%(nm,sm(3*mp.log(R/lP)/s)),end='')
    print()
print("\nHop spread over a length lk >> l (mean of a link at the lower density 1/lk^4), scalar, inserted m^2:  s=%.4f m^2 l^2/lk"%mp.sqrt(posn))
for lk in (1e-19,1e-15):
    for n,mG in (("electron",.511e-3),("Higgs",125.2),("top mass",172.6)):
        m=mG/EP; k=lk/lP; s=mp.sqrt(posn)*m**2/k/tP
        L=max(1/m,k); lnR=mp.log(4*L**3*mp.sqrt(posn)/k)   # exp(sT)=4 s L^3/m^2
        sd=(24*pi*I)**.25*mp.sqrt(m)/k**1.5/tP
        print("  lk=%g m %-9s rms e-fold %-22s noise=signal %-22s | spin-1/2 toy rms e-fold %s"%(lk,n,sm(2/s),sm(lnR/s),sm(2/sd)))

lk=(sD*mp.sqrt(.511e-3/EP)*(age/tP)/2)**(mp.mpf(2)/3)*lP
print("\nspin-1/2 toy, electron: one rms e-fold in the age of the universe needs lk > %.2g m"%lk)
# a largest boost B in some frame: free hops of proper time ~l reach at most B*l. Cone channel needs s4^2 m^4 l^2 (B l)^2/2 > 1.
for n,mG in (("electron",.511e-3),("Higgs",125.2)):
    print("scalar, %s: the near-cone channel closes if boosts stop below about %.1g"%(n,mp.sqrt(2)/(s4*(mG/EP)**2)))
