"""Exact reduction (see REPORT): C^{(r)}_{k,N} = D_op[ h_{N+1}-h_N + 1 - 2 Jbar^{(r)}_N ],
C^U = C^{(0)},  C^SU = sum_r (-1/N)^r C^{(r)} / sum_r (-1/N)^r.
h_N = < sum_l prod_{j!=l} (x+iP)(x+iQ)/(x(x+iS)) >_{GUE_N}, sigma=1 units, P=p sqrt(4 pi y)."""
from flint import arb, acb, ctx, fmpq
import math, sys, time
from kernel import seqs
I=acb(0,1)
def herm(z,n):
    phi=[acb(1)]
    for i in range(n): phi.append((z*phi[i]-(arb(i).sqrt()*phi[i-1] if i else 0))/arb(i+1).sqrt())
    return phi
def hN(P,Q,N,h,W,same):
    """returns h_N and h_{N+1}"""
    S=P+Q; n=int(W/h)+1; hh=arb(1)/round(1/h); out=[acb(0),acb(0)]
    for j in range(-n,n+1):
        v=arb(j)*hh-I*S/2; e1=v+I*S; m1=v+I*P; m2=v+I*Q
        _,psi=seqs(e1,N+1); fv=herm(v,N+1); f1=herm(m1,N+1)
        g=(-(v*v)/2).exp()*hh/(2*arb.pi()).sqrt()
        if same:
            d1=[acb(0)]+[arb(i).sqrt()*f1[i-1] for i in range(1,N+1)]
            K=1/(e1-m1); Kp=1/(e1-m1)**2; k=acb(0); kp=acb(0)
            for M in range(N+1):
                K-=psi[M]*f1[M]; Kp-=psi[M]*d1[M]; k+=fv[M]*f1[M]; kp+=fv[M]*d1[M]
                if M+1>=N: out[M+1-N]+=g*(I*P*Q)*I*(Kp*k-K*kp)
        else:
            f2=herm(m2,N+1)
            K1=1/(e1-m1);K2=1/(e1-m2);k1=acb(0);k2=acb(0)
            for M in range(N+1):
                K1-=psi[M]*f1[M];K2-=psi[M]*f2[M];k1+=fv[M]*f1[M];k2+=fv[M]*f2[M]
                if M+1>=N: out[M+1-N]+=g*(I*P*Q/(P-Q))*(K1*k2-K2*k1)
    return out
def Jbar0(P,Q,N,same):
    """1 - PQ/(P-Q) int_0^inf dt e^{-St-t^2} sum_{n=1}^N t^n((t+P)^n-(t+Q)^n)/n!  by Gauss-Legendre-free trapezoid in log t"""
    S=P+Q; tot=arb(0); h=arb(1)/40
    for j in range(-40*9*4,40*3+1):
        # tanh-sinh style: t=exp(u - exp(-u))
        u=arb(j)*h/ (4 if j<0 else 1) if False else arb(j)*h
        if j<-40*6: continue
        t=(u-(-u).exp()).exp(); dt=t*(1+(-u).exp())
        s=arb(0); a=arb(1);b=arb(1)
        for n in range(1,N+1):
            if same: s+=a*t*n*(t+P)**0 ; a=a*t*(t+P)/(n+1) if False else a*t*(t+P)/n   # replaced below
            else:
                a=a*t*(t+P)/n; b=b*t*(t+Q)/n; s+=a-b
        if same:
            s=arb(0); a=arb(1)            # d/dP of t^n (t+P)^n/n! = t * [t(t+P)]^{n-1}/(n-1)!
            for n in range(1,N+1):
                s+=t*a; a=a*t*(t+P)/n
        tot+=h*dt*(-S*t-t*t).exp()*s
    return 1-P*Q*tot/(1 if same else (P-Q))
def CU(k,N,y,h=None,W=None,parts=False):
    y=arb(y); u=(4*arb.pi()*y).sqrt(); uf=float(u.mid())
    h=h or 1/max(4,math.ceil((2*(k+1)*uf+15+4*math.sqrt(N))/6)); W=W or 2*math.sqrt(N)+12+(k+1)*uf
    a=acb(0); b=arb(0)
    eps=arb(2)**(-(ctx.prec//8))
    for p in range(1,int(k**.5)+1):
        if k%p: continue
        q=k//p; P=u*p;Q=u*q
        al=-arb(2)*(p+q)/(p*q)/(2 if p==q else 1); be=-arb(2)*(p-q)/(p*q)
        def both(P,Q):
            x=hN(P,Q,N,h,W,p==q); return x[1]-x[0], 1-2*Jbar0(P,Q,N,p==q)
        r=both(P,Q); a+=al*r[0]; b+=al*r[1]
        if p!=q:
            r1=both(P*(1+eps),Q*(1-eps)); r2=both(P*(1-eps),Q*(1+eps))
            a+=be*(r1[0]-r2[0])/(2*eps); b+=be*(r1[1]-r2[1])/(2*eps)
    return (a.real,b) if parts else a.real+b
if __name__=="__main__":
    import kernel
    ctx.prec=300
    for k,N,y in ((1,2,'0.3'),(1,3,'1'),(1,6,'0.2'),(2,2,'0.3'),(2,4,'0.2'),(3,5,'0.2'),(4,4,'0.3'),(6,3,'0.1')):
        print(k,N,y,CU(k,N,arb(y)).str(20,radius=False),kernel.C(k,N,arb(y),False).real.str(20,radius=False),flush=True)
