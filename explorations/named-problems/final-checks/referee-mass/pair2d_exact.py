# exact formulae for the 2D pair (density 1) against Monte Carlo
import subprocess, numpy as np
from mpmath import mp, besselj, besseli, quad, sqrt, pi, exp, factorial, linspace, sin
B='/tmp/claude-0/s/639107236518/scratchpad/rm/pair2d'
def EK2(m2,t):  # (1/4) sum_k (m^2/2)^k/k! J_k(m t)^2
    m=sqrt(m2); return sum((mp.mpf(m2)/2)**k/factorial(k)*besselj(k,m*t)**2 for k in range(80))/4
def EG2(m2,t):  # pole term + cut term
    c=mp.mpf(m2)**2/2; s2=-2*m2+sqrt(4*m2**2+c*c); A=c/(4*(s2+2*m2))
    f=lambda th:(lambda mu,s:s/(s*s+c*c)*besselj(0,sqrt(mu)*t)*4*m2*sin(th)*mp.cos(th)*2)(4*m2*sin(th)**2,4*m2*sin(th)*mp.cos(th))
    cut=quad(f,linspace(0,pi/2,9))/(4*pi)
    return A*besseli(0,sqrt(s2)*t)+cut, sqrt(s2)
print("EG2 at tau=0 (should be 1/4):",EG2(2,0)[0],EG2(1,0)[0],EG2(4,0)[0])
print(" m2 tau | mean(MC G, MC K, exact) | EG2 MC +- , exact | EK2 MC +-, exact | rate sigma")
for m2,V,S in [(2,2,10**6),(2,8,10**6),(2,18,10**6),(2,32,10**6),(1,18,10**6),(1,50,4*10**5),(4,8,2*10**6),(4,12.5,4*10**6)]:
    o=[float(x) for x in subprocess.check_output([B,str(m2),str(V),str(S),'7']).split()]
    t=o[1]; g,s=EG2(m2,t)
    print(f"{m2} {t:.3f} | {o[2]:.4f}({o[3]:.4f}) {o[4]:.4f}({o[5]:.4f}) {float(besselj(0,sqrt(m2)*t)/2):.4f} | {o[6]:.4f}({o[7]:.4f}) {float(g):.4f} | {o[8]:.5f}({o[9]:.5f}) {float(EK2(m2,t)):.5f} | {float(s):.4f}")
print("large tau: 4 pi m tau e^{-m^2/2} EK2 -> 1 + e^{-m^2} sin 2 m tau")
for t in (50,200,1000): print(t, float(4*pi*t*exp(-0.5)*EK2(1,t)), float(1+exp(-1)*sin(2*t)))
