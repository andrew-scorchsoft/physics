"""The family, derived independently of screen/. Units rho=1. Everything is exact in Q after
writing b_n = beta_n/sqrt6, a = alpha/sqrt6.
Poisson average: P(exactly n in between) = V^n e^-V/n!, V = C s^4, C = pi/24.
F(s) = sum beta_n V^n e^-V/n!.  sqrt6*g(Z) = alpha + (4pi/q) int s^2 F(s) K1(q s) ds, q = sqrt Z.
Small-Z series of K1(qs)/q gives: int sF = int s^3F = int s^5F = 0, int s^5 ln s F = -4 sqrt6/pi,
alpha = -2 pi int s^3 ln s F.  With H-numbers these become rational (gamma, ln 2, pi all drop out)."""
from fractions import Fraction as Q
from math import factorial
def poch(z,n):
    r=Q(1)
    for i in range(n): r*=z+i
    return r
def H(z,n):   # psi(z+n)-psi(z)
    return sum((Q(1)/(z+i) for i in range(n)),Q(0))
h=Q(1,2)
def rows(L):
    # Gamma(n+1/2)/sqrtpi ; Gamma(n+1) ; Gamma(n+3/2)/sqrtpi ; same times psi(n+3/2)-psi(3/2)
    c=[[],[],[],[]]
    for n in range(L+1):
        f=factorial(n)
        c[0].append(poch(h,n)/f); c[1].append(Q(1)); c[2].append(h*poch(3*h,n)/f)
        c[3].append(h*poch(3*h,n)/f*H(3*h,n))
    # int s^5 ln s F ds = C^{-3/2}/16 sum beta Gamma(n+3/2)psi(n+3/2)/n! (ln C part drops)
    # = -4sqrt6/pi  ->  sum(rational) = -64 sqrt6 C^{3/2}/(pi sqrtpi) = -64 sqrt6/24^{3/2} = -4/3
    return c,[Q(0),Q(0),Q(0),Q(-4,3)]
def solve(L,free):
    A,r=rows(L); idx=[n for n in range(L+1) if n not in free]; assert len(idx)==4
    M=[[A[i][n] for n in idx]+[r[i]-sum(A[i][n]*Q(v) for n,v in free.items())] for i in range(4)]
    for i in range(4):
        p=next(j for j in range(i,4) if M[j][i]!=0); M[i],M[p]=M[p],M[i]
        M[i]=[x/M[i][i] for x in M[i]]
        for j in range(4):
            if j!=i: M[j]=[x-M[j][i]*y for x,y in zip(M[j],M[i])]
    b=[Q(0)]*(L+1)
    for n,v in free.items(): b[n]=Q(v)
    for i,n in enumerate(idx): b[n]=M[i][4]
    # alpha = -2pi int s^3 ln s F = -(2pi/(16C)) sum beta psi(n+1) = -3 sum beta H_n
    return b,-3*sum(b[n]*H(Q(1),n) for n in range(L+1))
if __name__=="__main__":
    b,a=solve(3,{}); print("L=3: beta",*b,"alpha",a)
    assert (b,a)==([4,-36,64,-32],-4), "published minimal 4D values not reproduced"
    print("matches eq. coef4Dmin of 1403.1622")
    e=[Q(4)*x for x in (Q(1),Q(-9),Q(16),Q(-8))]
    for d in (4,5):
        b0,a0=solve(d,{**{k:0 for k in range(4,d)},d:1}); m,am=solve(d,{k:0 for k in range(4,d+1)})
        print(f"null direction beta_{d}=1:",*[x-y for x,y in zip(b0,m)],"d alpha",a0-am)
    for f in ({4:250,5:-86},{4:Q(500,2),5:-85}):
        b,a=solve(5,f); print("L=5",*b,"alpha",a,float(a/Q(6)**1)*6**.5, [float(x)/6**.5 for x in b])
