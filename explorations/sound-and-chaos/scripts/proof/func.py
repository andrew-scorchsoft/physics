# Test: energy functional at fixed area & charge. C0[phi]=d{bh^-d + int_0^bh [X/(n q)+d] b^(-d-1) db}, q=exp int b phi_b^2/(2n)
# Exact neutral family (Gravity 05 sec 7, m=3,n=2,c=2/5). Is 2nd variation along chi=eta e proportional to E[eta]?
import mpmath as mp
mp.mp.dps=30
n,d,m,c=2,3,3,mp.mpf(2)/5
Ch=1/(mp.mpf(1)/d-c/(d+2*m))
phi=lambda b:2*mp.sqrt(mp.mpf(n)/m)*mp.asin(mp.sqrt(c)*b**m)
phib=lambda b:2*mp.sqrt(mp.mpf(n)/m)*mp.sqrt(c)*m*b**(m-1)/mp.sqrt(1-c*b**(2*m))
q0=lambda b:1/(1-c*b**(2*m)); f=lambda b:1-Ch*(b**d/d-c*b**(d+2*m)/(d+2*m)); fb=lambda b:-Ch*(b**(d-1)-c*b**(d+2*m-1))
qb=lambda b:2*m*c*b**(2*m-1)*q0(b)**2
def Ub(b): v=q0(b)*f(b); vb=qb(b)*f(b)+q0(b)*fb(b); return n*q0(b)*(b*vb-d*v)
def U(p): return Ub((mp.sin(p/(2*mp.sqrt(mp.mpf(n)/m)))/mp.sqrt(c))**(mp.mpf(1)/m)) if p>0 else mp.mpf(-n*d)
e=lambda b:b*phib(b)
def C0(eps,eta,etab):
    P=lambda b:phi(b)+eps*eta(b)*e(b)
    h=mp.mpf(10)**-8
    eb=lambda b:mp.diff(e,b)
    Pb=lambda b:phib(b)+eps*(etab(b)*e(b)+eta(b)*eb(b))
    # gauss-legendre composite with cumulative log q
    N=60; xs,ws=GL; tot=mp.mpf(0); lq=mp.mpf(0)
    import bisect
    for i in range(N):
        a=mp.mpf(i)/N; w=mp.mpf(1)/N
        # cumulative within cell through polynomial integration matrix
        bs=[a+w*x for x in xs]; g=[b*Pb(b)**2/(2*n) for b in bs]
        for j,b in enumerate(bs):
            l=lq+w*sum(IM[j][k]*g[k] for k in range(len(xs)))
            tot+=w*ws[j]*(U(P(b))/(n*mp.e**l)+d)*b**(-d-1)
        lq+=w*sum(ws[k]*g[k] for k in range(len(xs)))
    return d*(1+tot)
import numpy as np
K=8; x_,w_=np.polynomial.legendre.leggauss(K)
xs=[mp.findroot(lambda t:mp.legendre(K,2*t-1),(mp.mpf(float(t))+1)/2) for t in x_]
ws=[]; 
def lag(k):
    return lambda t:mp.fprod((t-xs[j])/(xs[k]-xs[j]) for j in range(K) if j!=k)
ws=[mp.quad(lag(k),[0,1]) for k in range(K)]; IM=[[mp.quad(lag(k),[0,xs[j]]) for k in range(K)] for j in range(K)]; GL=(xs,ws)
r=lambda b:q0(b)*f(b)/b**d
def E(eta,etab): # neutral: e.Le=-n[C(n-1+u)]_b , C=Ch
    u=lambda b:e(b)**2/(2*n); 
    return mp.quad(lambda b:eta(b)**2*(-n*Ch*mp.diff(u,b))+b*r(b)*e(b)**2*etab(b)**2,[0,.5,1])
print('Ch exact',Ch,' functional at background',C0(0,lambda b:0,lambda b:0))
sf=(lambda b:mp.sqrt(f(b)),lambda b:fb(b)/(2*mp.sqrt(f(b))))
tests={'1-b^2':(lambda b:1-b*b,lambda b:-2*b),'1':(lambda b:mp.mpf(1),lambda b:mp.mpf(0)),'(1-b)b':(lambda b:b*(1-b),lambda b:1-2*b),'cos3b':(lambda b:mp.cos(3*b),lambda b:-3*mp.sin(3*b))}
h=mp.mpf('1e-4')
c0=C0(0,lambda b:0,lambda b:0)
for k,(a,b) in tests.items():
    p,mn=C0(h,a,b),C0(-h,a,b); d1=(p-mn)/(2*h); d2=(p+mn-2*c0)/h**2; en=E(a,b)
    print(k,'1st var %.2e'%d1,' 2nd var %.8f'%d2,' E[eta] %.8f'%en,' ratio %.8f'%(d2/en))
