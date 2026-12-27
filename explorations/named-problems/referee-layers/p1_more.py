import numpy as np, math
from math import lgamma,log,pi
from p1_threelayer import *
# (i) reduced cycle model (cycle lengths 1 and r only) at large n: does H/lead -> 1?
print("claim 1: reduced model / leading term")
for be,r in ((pi/3,3),(1.1,3),(1.2,3),(1.3,2),(1.25,2)):
    z=np.exp(-2j*be); w1=np.log(1+z); wr=np.log(1+z**r)
    row=[]
    for n in (60,61,62,63,300,301,302,3000,3001,3002,12000,12001,12002):
        tot=0; ld=0
        for a in range(max(0,n//2-14),n//2+16):
            b=n-a
            def wt(m,c): return -((m-c)//r)*log(r)-lgamma((m-c)//r+1)-lgamma(c+1)
            fa=np.arange(a%r,min(a,400)+1,r); fb=np.arange(b%r,min(b,400)+1,r)
            A=np.array([wt(a,int(c)) for c in fa]); BB=np.array([wt(b,int(c)) for c in fb])
            ff=np.outer(fa,fb)
            sh=-n*(1-1/r)*0 + (lgamma(n/2/r+1)*2+n/r*log(r))
            E=A[:,None]+BB[None,:]+sh+ff*(w1-wr/r)+(a*b)*wr/r-n*n/4*wr.real/r
            T=np.exp(E); tot+=T.sum(); ld+=T[ff==0].sum()
        row.append("%d:%.3f%+.3fi"%(n,(tot/ld).real,(tot/ld).imag))
    print(" beta %.3f r=%d"%(be,r)," ".join(row))
print("claim 3: c=3 scan, max |M(G)|/|h(s)|^3 over unbalanced G; slowest expected 1-3/s^2-ish")
for be in (pi/3,1.25,1.4,1.7,3*pi/8,pi/2):
    z=np.exp(-2j*be); f=fs(z,1+z); L=[]
    for s in (3,4,5,6):
        o=scan(3*s,3,z,f) if s<5 else None
        if o is None:
            break
        hh=abs(h(s,z,f))**3; bal=tuple(s if T in (1,2,4) else 0 for T in range(8))
        r,k=max((abs(v)/hh,k) for k,v in o if k!=bal); L.append("s%d %.4f %s"%(s,r,k))
    print(" beta %.3f"%be,"; ".join(L),flush=True)
print("claim 3: full W(a,b,2)/prediction, s=8, from exact sum over all graphs")
for be in (pi/3,1.25,1.4,1.7,pi/2):
    z=np.exp(-2j*be)
    for nm,f0 in (("1+z",1+z),("z",z),("1",1)):
        f=fs(z,f0); s=8; b=16; o=scan(b,2,z,f); hs=h(s,z,f); lead=lgamma(b+1)-2*lgamma(s+1); L=[]
        for a in (50,200,800,3200):
            tot=0
            for k,v in o:
                m=lgamma(b+1)-sum(lgamma(i+1) for i in k)-lead
                e=k[1]+k[2]+2*k[3]
                if abs(v)>0: tot+=np.exp(m+1j*np.angle(z)*(e-b)+a*(np.log(v)-2*np.log(hs)))
            L.append("a%d %.3f%+.3fi"%(a,tot.real,tot.imag))
        print(" beta %.3f f0=%s"%(be,nm),"; ".join(L),flush=True)
