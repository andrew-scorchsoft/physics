"""Claim B's number, own route: Riesz potentials in 4D, tau^(al-4)/H(al) <-> s^(-al/2), H=pi 2^(al-1) G(al/2) G(al/2-1)."""
from mpmath import mp,mpf,factorial,gamma,pi,sqrt
mp.dps=400; N=1100
beta=[mpf(125)/32,-mpf(1505)/32,mpf(1255)/8,-mpf(1055)/4,mpf(230),mpf(-80)]; al=-mpf(119)/32
F=[factorial(n) for n in range(N+2)]
w=[-sum(beta[n]*mpf(-1)**(j-n)/F[j-n]/F[n] for n in range(min(j,5)+1))/al for j in range(N)] # coeff of V^j
c=pi/24
Hh=[pi*mpf(2)**(4*j+3)*gamma(2*j+2)*gamma(2*j+1) for j in range(N)]
t=[w[j]*c**j*Hh[j] for j in range(N)]     # transform, s^-(2j+2), step 2 -> index n=j+1
r=[]
for n in range(N): r.append(t[n]+sum(t[i]*r[n-1-i] for i in range(n)))
co=[r[j]/Hh[j] for j in range(N)]
f=lambda T:float(sum(co[j]*mpf(T)**(4*j) for j in range(N)))
h=.05; I=0
for k in range(int(7/h)):
    T=(k+.5)*h; I+=T*f(T)**2*h
    if (k+1)%40==0 or k==int(7/h)-1: print(f'tau<{T+h/2:.1f}: rate/sqrt(eps) = {.5*(4*3.141592653589793*I)**.5:.4f}   r={f(T):+.3e}')
