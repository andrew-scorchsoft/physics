"""Referee's own numbers, written before opening the authors' proof or scripts.
No strain data. One-port horizon: R=(1-C)/(1+C), C = i(g*D/pi) sum_n w_n/(w-nD+iG/2)."""
import numpy as np
pi=np.pi
def kerr(a):
    rp=1+np.sqrt(1-a*a); k=np.sqrt(1-a*a)/(rp*rp+a*a); return rp,k,a/(rp*rp+a*a)
rp,k,Om=kerr(.6725); M=67.9*4.925491e-6
print("kappa M",k,"m Omega M",2*Om)
for al in (8*pi,4*np.log(2),20.7,2.7): print("alpha %.3f T=%.2f ms"%(al,16*pi**2/(al*k)*M*1e3))
# 220 frequency, Berti fit
w=1.5251-1.1568*(1-.6725)**.1292; Q=.7+1.4187*(1-.6725)**(-.499)
print("w220 M",w,"Q",Q,"(w-2Om)/spacing alpha=8pi:",(w-2*Om)/k, " alpha=4ln2:",(w-2*Om)/(k*4*np.log(2)/(8*pi)))
print("tau220 ms",2*Q/w*M*1e3)
for r in (.13,.015): print("G/D",r,"exp(-pi r) %.3f exp(-2pi r) %.3f"%(np.exp(-pi*r),np.exp(-2*pi*r)))
# round trip to a surface one Planck length (proper) outside the horizon
lp=1.616e-35; Mm=67.9*1476.6; a=.6725; rm=2-rp; S=rp*rp  # pole
eps=(lp/Mm)**2*(rp-rm)/(4*(rp*rp+a*a))
def rs(r): return r+2*rp/(rp-rm)*np.log(abs(r-rp)/2)-2*rm/(rp-rm)*np.log(abs(r-rm)/2)
rsp=lambda e: rp+2*rp/(rp-rm)*np.log(e/2)-2*rm/(rp-rm)*np.log((rp-rm)/2)
# note tortoise coefficient near horizon is 1/(2 kappa)
print("round trip barrier(r=3M ish)->Planck surface ms",2*(rs(2.6)-rsp(eps))*M*1e3)
# 0.618 bound: brute force over g, comb summed directly, FFT to time
D=1.;T=2*pi/D;N=2**10;om=np.arange(N)*D/N   # one period -> coefficients r_n
def coeffs(g,G):
    n=np.arange(-20000,20001)
    C=np.array([1j*g*D/pi*np.sum(1/(x-n*D+.5j*G)) for x in om])
    R=(1-C)/(1+C); return np.fft.fft(R)/N, R  # R=sum r_n e^{i n w T}: r_n = mean R e^{-i n w T}
best=[]
for g in (.1,.2,.2360,.3,.5,1.,2.,4.236,8):
    r,R=coeffs(g,.02); f=np.exp(pi*.02)
    print("g",g,"r0..r3",np.round(r[:4].real,4),"max|r0|,|r1|/decay",max(abs(r[0]),abs(r[1])*f), "p-formula",(1-g)/(1+g))
