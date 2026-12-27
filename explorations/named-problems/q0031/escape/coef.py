"""(With pub=True: the published form of 2604.24812 eq. 46, C e^s/(1+b e^s), which keeps the identity in exp(L).)
Poles and tail Taylor series of F(s) = C(e^s-1)/(1+b(e^s-1)), b = m^2 C, or C(e^s-1) for m = 0."""
import sys
from mpmath import mp,mpf,mpc,log,pi,exp,euler,factorial
mp.dps=150
def coef(m,J=4,T=90,pub=False):
    C=exp(euler)/2; m=mpf(m); b=m*m*C; e=[1/factorial(k) for k in range(T)]
    num=[mpf(0)]+[C*x for x in e[1:]]; den=[mpf(1)]+[b*x for x in e[1:]]; c=[]
    for k in range(T): c.append(num[k]-sum(den[i]*c[k-i] for i in range(1,k+1)))
    P=[]
    if pub:
        num=[C*x for x in e]; den=[1+b]+[b*x for x in e[1:]]; c=[]
        for k in range(T): c.append((num[k]-sum(den[i]*c[k-i] for i in range(1,k+1)))/den[0])
    if m>0:
        s0=log(1/b) if pub else log(abs((1-b)/b)); r=1/(m*m) if pub else 1/(m*m*(1-b)); im=[pi*(2*j+1) for j in range(J)] if b<1 or pub else [2*pi*j for j in range(J)]
        for y in im:
            s=mpc(s0,y); w=r if y==0 else 2*r; P.append((s,w))     # Re of w/(L-s) covers the conjugate pair
            for k in range(T): c[k]-=mp.re(-w/s**(k+1))
    return P,c
def write(m,fn,**k):
    P,c=coef(m,**k); f=open(fn,"w"); print(len(P),file=f)
    for s,w in P: print(float(s.real),float(s.imag),float(w),0.,file=f)
    print(len(c),file=f); [print(mp.nstr(x,17),file=f) for x in c]; f.close()
if __name__=="__main__":
    if sys.argv[1]=="star":     # the special mass, F = C(1-exp(-s))
        C=exp(euler)/2; f=open(sys.argv[2],"w"); print(0,120,0.0,file=f); [print(mp.nstr(-C*(-1)**k/factorial(k),17),file=f) for k in range(1,120)]; f.close()
    elif sys.argv[1][0]=="p": write(sys.argv[1][1:],sys.argv[2],pub=True)
    else: write(sys.argv[1],sys.argv[2],**({"T":120} if float(sys.argv[1])==0 else {}))
