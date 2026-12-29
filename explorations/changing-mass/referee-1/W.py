# Theorem 6 lower bound W(tau) for D=2, rho=1, m^2=1, A=1, by direct Volterra steps; and Theorem 8's W~.
import numpy as np
from scipy.special import j0
from scipy.stats import poisson
from numpy.polynomial.legendre import leggauss
def lag(s,M):
    L=np.ones(M+1);L[1]=1-s
    for k in range(1,M):L[k+1]=((2*k+1-s)*L[k]-k*L[k-1])/(k+1)
    return L
def solve(g,lam,T,h=0.1,n=160):
    ts=np.arange(0,T+h/2,h);W=np.zeros(len(ts));W[0]=g(np.array([0.]))[0]
    x,w=leggauss(n);x=(x+1)/2;w=w/2;U,V=np.meshgrid(x,x);ww=np.outer(w,w)/2
    a=np.sqrt((1-U)*(1-V));b=np.sqrt(U*V)
    for i in range(1,len(ts)):
        t=ts[i];W[i]=W[i-1];G=g(t*a)*ww*t*t*lam
        for _ in range(4):W[i]=g(np.array([t]))[0]+np.sum(G*np.interp(t*b,ts[:i+1],W[:i+1]))
    return ts,W
m2,A=1.,1.
g=lambda t:j0(np.sqrt(m2)*t)**2/4
L=lag(m2/2,3000)**2/4
tt=np.linspace(0,62,3000);gt=np.array([np.sum(L[:N+1]*poisson.pmf(np.arange(N+1),t*t/2)) for t in tt for N in [int(t*t/2+12*t+30)]])
gg=lambda t:np.interp(t,tt,gt)
kap=np.sqrt(-2*m2+np.sqrt(4*m2**2+(A*A/2)**2))
for name,f in(("W",g),("Wtilde",gg)):
    ts,W=solve(f,A*A,60)
    print(name,[(T,float("%.5g"%W[round(T/.1)])) for T in(4,8,12,16,20,30,40,60)],"rate 40-60:",np.log(W[-1]/W[400])/20,"kappa",kap)
