"""Constants in quiet-vacuum/PROOF.md, and how large T must be before the plain moment proof of Theorem 1 bites for wide blobs."""
from math import pi,sqrt,exp
from scipy.integrate import quad
K=1/(2*pi*sqrt(6)); S=quad(lambda s:exp(-pi*s*s/24),0,20)[0]; m2=2*pi*S/3
rt=12*pi**2*quad(lambda u:(u*u+(1-u)**2)**2,0,1)[0]; print("S",S,"second moment",m2,"retraced",rt,"loops",7.2*pi**3,"sum",rt+7.2*pi**3)
lo=.5*m2**1.5/sqrt(rt)/(2*pi); hi=.5*4*sqrt(m2)/(4*pi); print("limits for wide blobs, times kappa T/sigma^4:",lo,hi," times T/sigma^4:",lo*K,hi*K)
for n,c in (("low",lo*K),("random matrix",.0150),("high",hi*K)): s=(c*8e60)**.25; print(n,"sigma",f"{s:.3g} l = {s*1.616e-35:.3g} m, energy {1.973e-19/(s*1.616e-35):.3g} TeV")
# sizes of the ordinary part and of the noise in tr D^2 and tr D^4 per volume, slab, blob waves k > 1/2sigma for the fourth
o2=sqrt(pi)/(16*pi**2); n2=m2*K**2/(16*pi**2)**2; print(f"tr D^2: ordinary/noise = {o2/n2:.3g} sigma^7/T")
o4=quad(lambda k:exp(-8*k*k)/k**2,.5,9)[0]/(16*pi**2); n4=rt*K**4/(16*pi**2)**2/(64*pi**2); print(f"tr D^4: ordinary/noise = {o4/n4:.3g} sigma^13/T")
print("light-cone sum: averaged rule / links =",1/sqrt(2)," (integral of exp(-2V) over integral of exp(-V))")
for s in (.6,1,1.5): print("sigma",s,"t f(t) in closed form:",16*pi**2*s**4*(S/2)/(2*s*sqrt(2*pi)))
