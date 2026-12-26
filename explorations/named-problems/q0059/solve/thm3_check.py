"""Check of theorem 3: W(a,sc,c) -> N* z^b h(s)^(ac), and max |H(B)| sits at equal disjoint B."""
import subprocess
from math import factorial,comb,log2
from cmath import exp,pi,log as clog
from math import log
BIN='./three'  # build first: g++ -O3 -o three three.cpp
for mode in (0,1):
  for be in (0.36,0.40,0.44,0.48,0.54,0.61):
    z=exp(-2j*pi*be); f=lambda t:[[1+z,z][mode],z**-9,z**16,z**-8][t] if t<4 else 1
    h=lambda s:sum(comb(s,t)*z**t*f(t) for t in range(s+1))
    for c,s in ((2,6),(2,12),(2,18),(3,6)):
        b=c*s; A=60
        o=subprocess.run([BIN,str(be),str(mode),str(b),str(c),str(A)],capture_output=True,text=True).stdout.strip().split('\n')
        mH=float(o[0].split()[2]); r=[]
        for a in (5,20,60):
            l=o[a+1].split(); W=complex(float(l[1]),float(l[2])); r.append(exp(clog(W)-log(factorial(b)//factorial(s)**c)-b*clog(z)-a*c*clog(h(s))))
        r=[abs(x) for x in r];print("mode %d beta/pi %.2f c=%d s=%d  max|H|/|h|^c=%.4f  |h(s)|=%.2f  W/theorem at a=5,20,60: %.3f %.3f %.4f"%(mode,be,c,s,mH/abs(h(s))**c,abs(h(s)),*r),flush=True)
