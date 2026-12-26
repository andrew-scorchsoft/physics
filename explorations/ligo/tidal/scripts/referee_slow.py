"""Referee: independent check of slow-conversion stability. Rayleigh quotient of the radial functional (Chandrasekhar 1964)
in a finite-element basis for zeta=r^2 e^{-nu/2} xi_r, continuous across the density jump (= slow conversion).
Lowest omega^2>0 => stable. Compared with the zero-frequency node count of referee_star.c."""
from referee_two import *
from scipy.integrate import solve_ivp
from scipy.linalg import eigh
def profile(arr,hc,N=1500):
    ps=list(arr); q0=[(q.type,q.h0,q.a,q.b,q.c,q.d) for q in ps]
    def eos(h,i):
        t,h0,A,Bb,Cc,Dd=q0[i]
        if t==0:
            x=(np.exp(h)*Dd-1-Cc)*(Bb-1)/(Bb*A); r=max(x,1e-300)**(1/(Bb-1)); p=A*r**Bb; e=(1+Cc)*r+p/(Bb-1); return e,p,Bb*p/(e+p)
        k=1+1/A; w=Cc*np.exp(k*(h-h0)); p=Bb+(w-Cc)/k; return w-p,p,A
    i=max(j for j,q in enumerate(q0) if q[1]<hc); e,p,c=eos(hc,i); d=1e-5*(hc-q0[i][1]); r=np.sqrt(3*d/(2*np.pi*(e+3*p))); y=[r,4/3*np.pi*e*r**3]; h=hc-d; out=[]
    while i>=0:
        lo=q0[i][1] if i else 1e-6
        f=lambda h,y,i=i: (lambda e,p: (lambda rh:[rh,4*np.pi*y[0]**2*e*rh])(-y[0]*(y[0]-2*y[1])/(y[1]+4*np.pi*y[0]**3*p)))(*eos(h,i)[:2])
        s=solve_ivp(f,(h,lo),y,rtol=1e-9,atol=1e-14,dense_output=True); hh=np.interp(np.linspace(0,1,max(40,N)),(s.y[0]-s.y[0][0])/(s.y[0][-1]-s.y[0][0]),s.t); Y=s.sol(hh)
        E=np.array([eos(x,i) for x in hh]); out.append((hh,Y[0],Y[1],E)); y=s.y[:,-1]; h=lo; i-=1
    return out
def omega2(arr,hc,N=400):
    """returns lowest omega^2 (km^-2, with nu(surface) normalised so g_tt matches) for continuous displacement"""
    pr=profile(arr,hc,N); K=[];Mm=[]; n=sum(len(p[0])-1 for p in pr)+1; A=np.zeros((n,n));Bm=np.zeros((n,n)); j=0
    for hh,r,m,E in pr:
        for a in range(len(hh)-1):
            dr=r[a+1]-r[a]; rm=(r[a]+r[a+1])/2; mm=(m[a]+m[a+1])/2; e,p,c=E[a:a+2].mean(0); h=(hh[a]+hh[a+1])/2
            el2=1/np.sqrt(1-2*mm/rm); en2=np.exp(-h) # e^{lambda/2}, e^{nu/2} up to a constant
            w=e+p; pp=-w*(mm+4*np.pi*rm**3*p)/(rm*(rm-2*mm))
            P=el2*en2**3*c*w/rm**2; Q=-4*el2*en2**3*pp/rm**3-8*np.pi*el2**3*en2**3*p*w/rm**2+el2*en2**3*pp**2/(w*rm**2); W=el2**3*en2*w/rm**2
            s=np.array([[1,-1],[-1,1]])/dr*P; u=np.array([[1/3,1/6],[1/6,1/3]])*dr
            A[j:j+2,j:j+2]+=s-Q*u; Bm[j:j+2,j:j+2]+=W*u; j+=1
    return eigh(A[1:,1:],Bm[1:,1:],eigvals_only=True,subset_by_index=[0,1])
def omega2_fast(arr,hc,N=400):
    """same functional with fast conversion. There xi/r - Dp/(r p') is continuous, so zeta is free to jump; the interface then
    adds the boundary term (zeta+ - zeta-)^2 /(1/k+ - 1/k-) with k set by the pressure gradient."""
    pr=profile(arr,hc,N); n=sum(len(p[0]) for p in pr); A=np.zeros((n,n));Bm=np.zeros((n,n)); j=0; ends=[]
    for hh,r,m,E in pr:
        st=j
        for a in range(len(hh)-1):
            dr=r[a+1]-r[a]; rm=(r[a]+r[a+1])/2; mm=(m[a]+m[a+1])/2; e,p,c=E[a:a+2].mean(0); h=(hh[a]+hh[a+1])/2
            el2=1/np.sqrt(1-2*mm/rm); en2=np.exp(-h); w=e+p; pp=-w*(mm+4*np.pi*rm**3*p)/(rm*(rm-2*mm))
            P=el2*en2**3*c*w/rm**2; Q=-4*el2*en2**3*pp/rm**3-8*np.pi*el2**3*en2**3*p*w/rm**2+el2*en2**3*pp**2/(w*rm**2); W=el2**3*en2*w/rm**2
            s=np.array([[1,-1],[-1,1]])/dr*P; u=np.array([[1/3,1/6],[1/6,1/3]])*dr
            A[j:j+2,j:j+2]+=s-Q*u; Bm[j:j+2,j:j+2]+=W*u; j+=1
        ends.append((st,j,r,m,E,hh)); j+=1
    # zeta = r^2 e^{-nu/2} xi; Dp = -e^{nu/2} r^-2 c w zeta'. Natural flux F = P zeta' = -el2 en2^2 Dp must balance the interface term.
    # Junction: xi+ - xi- = Dp (1/p'+ - 1/p'-), so zeta+ - zeta- = r^2/en2 * Dp * d, F = -(el2 en2^3/r^2) (zeta+-zeta-)/d
    for (s0,e0,r,m,E,hh),(s1,e1,r1,m1,E1,hh1) in zip(ends[:-1],ends[1:]):
        R,M_=r[-1],m[-1]; ei,p=E[-1][0],E[-1][1]; eo=E1[0][0]; el2=1/np.sqrt(1-2*M_/R); en2=np.exp(-hh[-1]); g=(M_+4*np.pi*R**3*p)/(R*(R-2*M_))
        d=-1/((eo+p)*g)+1/((ei+p)*g); 
        if abs(ei-eo)<1e-5*ei: d=-1e-5/((ei+p)*g)
        k=-el2*en2**3/R**2/d; q=[e0,s1]; A[np.ix_(q,q)]+=k*np.array([[1,-1],[-1,1]])
    return eigh(A[1:,1:],Bm[1:,1:],eigvals_only=True,subset_by_index=[0,0])[0]
if __name__=="__main__":
    import sys
    s0=build(None,[(300,1/3,1)]); from scipy.optimize import brentq
    print("self-bound s=1/3: omega2 at 0.98,1.02 of critical h",[omega2(s0,.451396*x)[0] for x in (.98,1.02)])
    base=crust(nt=1.); s=1/3
    for de1,de2 in ((60.,677.),(60.,400.),(82.,1000.)):
        p=pcrit(base,de1,s); a=build(base,[(de1,s,p),(de2,s,1)]); h0=a[len(a)-1].h0; hc=h0+np.geomspace(1e-4,.8,300); o=seq(a,hc,24); i=np.argmax(o[:,5]>0); j=np.argmin(np.abs(o[:i,0]-1.4))
        print("de1",de1,"de2",de2,"p_t",round(p,1),"slow-stable down to M=%.3f"%o[i-1,0],"star near 1.4: M,R,L",o[j,:3].round(3),"counts fast,slow",o[j,4:],"omega2 there",omega2(a,hc[j])[0],"at counts' edge",omega2(a,hc[i-1])[0],omega2(a,hc[min(i+3,299)])[0],flush=True)
