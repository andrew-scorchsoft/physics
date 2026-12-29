"""Report 3d: cut hhat off at n steps; is the disagreement small for ALL clock readings, or only inside the tilt window?"""
from r3_claim3 import *
N=6;h=[loc(randh(),x,N) for x in range(N-1)];sig=.05;dst=1/(4*e);n=2;ep=2e-3
near=lambda x:[y for y in range(N-1) if abs(y-x)<n]
f=lambda x,T:hhat(x,T,h,N,sig,400,near(x))
for d in (0,.5,1,5,20,60):
    T=np.arange(N-1)*d*dst; w=0
    for x,y in ((0,1),(1,2),(2,3)):
        def D(a,b): Tp=T.copy();Tp[b]+=ep;Tm=T.copy();Tm[b]-=ep;return (f(a,Tp)-f(a,Tm))/(2*ep)
        A,B=f(x,T),f(y,T); w=max(w,nrm(-1j*D(y,x)+1j*D(x,y)+A@B-B@A))
    print(f"tilt/delta*={d}: worst disagreement of neighbours, cut at n={n}: {w:.2e}")
