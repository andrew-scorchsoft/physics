# Quick kill test for D22: cap c2 on dp/de, one density jump converted slowly.
# Slow neutral mode <=> det d(Ncore,Nshell)/d(pc,pint)=0 for frozen composition.
import numpy as np,sys
def star(pc,pi,c2,e0,e1,n=700):
    # outer: p=c2(e-e0); inner: p=c2(e-e1), e1>=e0. integrate in log enthalpy h
    # dh=dp/(e+p)
    def seg(e_,pstart,pend,m,r,centre):
        E=lambda p:e_+p/c2
        # p as function of h: e+p = e_+p(1+1/c2) ; h = k ln((e_+p/k)/e_), k=c2/(1+c2)
        k=c2/(1+c2)
        H=lambda p:k*np.log(1+p/(k*e_)); P=lambda h:k*e_*(np.exp(h/k)-1)
        h=H(pstart);hf=H(pend)
        N=0.
        dens=lambda h:np.exp(h/c2)   # baryon density up to phase constant
        if centre:
            dh=(h-hf)*1e-4
            r=np.sqrt(6*dh/(4*np.pi*(E(pstart)+3*pstart))); m=4/3*np.pi*r**3*E(pstart); N=4/3*np.pi*r**3*dens(h); h-=dh
        # integrate in y=sqrt-like var: uniform in h
        s=(h-hf)/n
        def f(h,y):
            r,m,N=y; p=P(h)
            g=(m+4*np.pi*r**3*p)/(r*(r-2*m))   # -dh/dr
            dr=1/g
            return np.array([dr,4*np.pi*r*r*E(p)*dr,4*np.pi*r*r*dens(h)/np.sqrt(1-2*m/r)*dr])
        y=np.array([r,m,N])
        for i in range(n):
            k1=f(h,y);k2=f(h-s/2,y+s/2*k1);k3=f(h-s/2,y+s/2*k2);k4=f(h-s,y+s*k3)
            y=y+s/6*(k1+2*k2+2*k3+k4);h-=s
        return y
    r,m,Nc=seg(e1,pc,pi,0,0,True)
    if pi<=0: return r,m,Nc,0
    r,m,Ns=seg(e0,pi,0.,m,r,False)
    return r,m,Nc,Ns
def det(pc,pi,c2,e1):
    d=1e-3
    a=star(pc*(1+d),pi,c2,1,e1);b=star(pc*(1-d),pi,c2,1,e1)
    c=star(pc,pi*(1+d),c2,1,e1);e=star(pc,pi*(1-d),c2,1,e1)
    J=np.array([[a[2]-b[2],c[2]-e[2]],[a[3]-b[3],c[3]-e[3]]])/(2*d)
    return J[0,0]*J[1,1]-J[0,1]*J[1,0]
FS=[.1,.3,.6,.8,.9,.97]
ES=[1.0,1.02,1.05,1.1,1.2,1.5,2.5,6,30]
if __name__=="__main__":
    for c2 in [float(x) for x in sys.argv[1:]]:
        # single phase reference: max mass star
        ps=np.geomspace(.02,20,90); M=[star(p,p*.3,c2,1,1.0) for p in ps]
        ms=np.array([x[1] for x in M]);i=ms.argmax()
        from numpy import polyfit
        q=np.polyfit(np.log(ps[i-1:i+2]),ms[i-1:i+2],2);pm=np.exp(-q[1]/2/q[0]);s=star(pm,pm*.3,c2,1,1.0)
        ref=s[1]/s[0]; print("c2",c2,"one-phase limit M/R",round(ref,5),"pc",round(pm,4))
        best=[]
        for e1 in ES:
            for f in FS:
                pi=f*pm
                prev=None;C=0;pcs=pi*(1+np.geomspace(.003,300,60))
                # stable branch starts with tiny core: follow until det changes sign
                for pc in pcs:
                    d=det(pc,pi,c2,e1)
                    if prev is not None and d*prev<0: break
                    prev=d
                    s=star(pc,pi,c2,1,e1);last=(s[1]/s[0],pc)
                    C=max(C,last[0])
                best.append((C,e1,round(f,2),round(last[1]/pm,3)))
        best.sort(reverse=True)
        for b in [x for x in best if x[1]==1.0]: print("   control",b)
        for b in best[:10]: print("   M/R %.5f ratio %.4f  e1 %g  pt/pm %g  pc/pm %g"%(b[0],b[0]/ref,*b[1:]))
