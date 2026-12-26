"""Independent solver. Input: grid l=log b, u(l)>=0, K(l)>=0 (arbitrary normalisation K0), horizon at end of grid.
Work with logs so throats (q ~ e^{huge}) are harmless. Unknown scales fixed by: f(0)=1,f(l_h)=0, target H.
D=Q^2 b^k K/q ; dC/dl=-D ; R=C b^d/q ; dx/dl=R.  Given shape: D=lam*Dhat, C=C_h+lam*S, S=int_l^lh Dhat."""
import numpy as np
def cum(y,x):  # cumulative trapezoid from left
    return np.concatenate([[0],np.cumsum(.5*(y[1:]+y[:-1])*np.diff(x))])
def solve(l,u,logK,a,n):
    d=n+1;k=n-1; H=1+d*a/k
    lq=cum(u,l)
    ld=k*l+logK-lq; Dh=np.exp(ld-ld.max())
    # int from -inf handled by analytic tail  D~e^{k l}
    S=cum(Dh[::-1],-l[::-1])[::-1]
    S0=S[0]+Dh[0]/k
    lam=(H-1)/S0                       # C_h=1 units
    c=1+lam*S; D=lam*Dh
    lr=d*l-lq; Rh=c*np.exp(lr-lr.max())
    # x: int R dl = 1 ; compute from both ends (cancellation-safe 1-x)
    tail=Rh[0]/d
    I=cum(Rh,l)+tail; J=cum(Rh[::-1],-l[::-1])[::-1]
    N=I[-1]
    return dict(l=l,u=u,c=c,D=D,R=Rh/N,f=J/N,x=I/N,H=H,n=n,delta=Rh[-1]/N,up=None,S=lam*S)
def form(b,uprime,kap):
    """tridiagonal of E/(n C_h) in eta (P1 elements) and functional v: deltaP/C_h=v.eta ; P/C_h=H-1"""
    l,u,c,D,R,f,n=[b[z] for z in 'l u c D R f n'.split()];k=n-1;h=np.diff(l)
    dM=c*uprime+D*(kap-2*u)            # dM/dl, analytic
    m=lambda y:.5*(y[1:]+y[:-1])
    dMm=m(dM);
    # stiffness int 2 u c f/R eta_l^2 dl
    s=m(2*u*c*f/R)/h
    # mass -int eta^2 dM (consistent, P1, midpoint coefficient)
    A=np.zeros(len(l));B=np.zeros(len(h))
    A[:-1]+=s-dMm*h/3;A[1:]+=s-dMm*h/3;B+=-s-dMm*h/6
    # left tail: eta const for l<l0 ; M(0)=kH : -eta0^2 (M(l0)-kH)
    M=c*(k+u)+D
    A[0]-= -(D[0]*0) + (M[0]-k*b['H'])
    # deltaP functional
    v=np.zeros(len(l)); v[-1]+=D[-1]
    g=m(D)*k; v[:-1]-=g*h/2; v[1:]-=g*h/2
    g=m(D+u*b['S']); v[:-1]+=g; v[1:]-=g
    v[0]-=D[0]                          # tail  int_{-inf}^{l0} k D eta
    return A,B,v
def ldl(A,B,v):
    """count of negative pivots and v^T T^-1 v (Thomas)"""
    N=len(A);p=A[0];y=v[0];neg=int(p<0);q=y*y/p;mn=p
    for i in range(1,N):
        r=B[i-1]/p; p=A[i]-B[i-1]*r; y=v[i]-r*y
        neg+=p<0; q+=y*y/p
    return neg,q
def analyse(l,u,up,logK,kap,a,n):
    b=solve(l,u,logK,a,n);A,B,v=form(b,up,kap);neg,q=ldl(A,B,v)
    d=n+1;h1=b['H']-1
    # full form over n C_h: E/n + 2 th dP/n + th^2 P/n ; Fstar/C_h = h1 - q/n
    F=h1-q/n; det=F-h1**2/(n*b['H'])
    return dict(neg=neg,F=F,det=det,ratio=b['delta']/d,b=b)
