#!/usr/bin/env python3
"""Actual full attached-upper K bilocal on the inherited lower four-open tree.
Stripped common BPZ/CP/current phase. D504 determinant formula reused with independent
J,O positions in the one A leg and Y in its own leg. Not K_vert or entire N1M4 master action.
"""
import numpy as np
from numpy.polynomial.legendre import leggauss
import sys
RDT=np.longdouble; CDT=np.clongdouble
ALT=False
class J:
    __array_priority__=10000
    def __init__(self,v,d=0):self.v=np.asarray(v,dtype=CDT);self.d=np.asarray(d,dtype=CDT)
    def c(self,x):return x if isinstance(x,J) else J(x)
    def __add__(self,x):x=self.c(x);return J(self.v+x.v,self.d+x.d)
    __radd__=__add__
    def __neg__(self):return J(-self.v,-self.d)
    def __sub__(self,x):return self+-self.c(x)
    def __rsub__(self,x):return self.c(x)+-self
    def __mul__(self,x):x=self.c(x);return J(self.v*x.v,self.d*x.v+self.v*x.d)
    __rmul__=__mul__
    def __truediv__(self,x):x=self.c(x);return J(self.v/x.v,(self.d*x.v-self.v*x.d)/x.v**2)
    def __rtruediv__(self,x):return self.c(x)/self
    def __pow__(self,n):return J(self.v**n,n*self.v**(n-1)*self.d)
def mm(g,h):
    a,b,c,d=g;e,f,k,l=h;return (a*e+b*k,a*f+b*l,c*e+d*k,c*f+d*l)
def val(g,w):
    a,b,c,d=g;return (a*w+b)/(c*w+d)
def deriv(g,w):
    a,b,c,d=g;return (a*d-b*c)/(c*w+d)**2
def germ(j,a,b):return (j*b+a,j,b,1)
def geom(alpha,v,part,word,phase,attached=False):
    t=J(v,1);r0=1/RDT(4*alpha*alpha);t0=4*r0/(1+r0)**2;R=(1+r0)/(alpha*(1-r0));delta=1/RDT(alpha*(4*alpha*alpha-1))
    if part=='C':
        b0=R/2+delta*(1-2*t)/(1-2*t0);b1=R*(2*t-1)/2-delta*(1-2*t)/(1-2*t0);b2=-R/2+delta*(1-2*t)/(1-2*t0)
        g0=germ(0,R*t,b0);g1=germ(t,R*t*(1-t),b1);g2=germ(1,R*(1-t),b2)
        p=[J(-1),2-t,2*t/(1+t),t/2][phase]
    else:
        r=t;tl=4*r/(1+r)**2;T=(1,-(1-r)/(1+r),1,0);TG=(0,4*r,(1+r)*(r-1),(1+r)**2)
        f1=(2,0,1,2*alpha);f2=(1,2*alpha,-1,2*alpha);f3=(1,-2*alpha,2,0)
        ext=[mm(TG,f3),mm(TG,f1),mm(T,f3),mm(T,f1)]
        if part=='R':
            MR=(1,-tl,1,0);g0,g1,g2=[mm(MR,ext[k]) for k in [1,2,3]]
        else:g0,g1,g2=ext[:3]
        if part=='L':p=val(TG,[-1,0.5,2][phase])
        else:
            w=((4*alpha*alpha*r)**0.5 if ALT else (1+4*alpha*alpha*r)/2)*phase;p=val(mm(MR,mm(T,f2)),w)
    # word1 D,Y,A,mu. word2 Y,D,A,mu. Shift D to zero, mu stays infinity.
    gd,gy=(g0,g1) if word==1 else (g1,g0)
    d=val(gd,0); aD=deriv(gd,0); y=val(gy,0)-d
    ga=mm((1,-d,0,1),g2);a=val(ga,0);p=p-d
    if attached:p=y
    return ga,a,aD,y,p

def terms(a,p,x,z,y,b,db,dD,dp,vert=False):
    Cb=p*p*db/(a*a*(a-p));Cd=b*p*(b-p)*dD/(a*(a-b)*(a-p));Cv=-b*b*dp/(a*a*(a-b))
    C=Cb+Cd+Cv;Cp=Cb*(-2/a-1/(a-p))+Cd*(-1/a-1/(a-b)-1/(a-p))+Cv*(-2/a-1/(a-b))
    if vert:
        E=1/(y*y*(a-p))+1/(p*(a-y)**2);Ep=-1/(y*y*(a-p)**2)-2/(p*(a-y)**3)
    else:
        E=1/(y*y*(a-p)**2)-1/(p*p*(a-y)**2);Ep=-2/(y*y*(a-p)**3)+2/(p*p*(a-y)**3)
    P=(a-x)**2*(a-z)*(a-y)**4;Pp=2*(a-x)*(a-z)*(a-y)**4+(a-x)**2*(a-y)**4+4*(a-x)**2*(a-z)*(a-y)**3
    return -((Cp*P+C*Pp)*E+2*C*P*Ep)/4

def one(alpha,v,zz,xx,part,word,phase,vertical=False,attached=False):
    ga,a,aD,y,p=geom(alpha,v,part,word,phase,attached)
    Z=val(ga,zz);X=val(ga,xx);P=deriv(ga,zz).v*deriv(ga,xx).v
    av=a.v;pv=p.v;x=X.v;z=Z.v;yv=y.v;dD=aD.d/aD.v
    if attached:
        # Exact separate full allocation limit p=y, dp=dy: -H/D as in D504.
        return P/(z-x)*(dD/av-a.d/av**2)/4
    if vertical:G=terms(av,pv,x,z,yv,yv,0,0,1,True)
    else:
        G=terms(av,pv,x,z,yv,yv,y.d,dD,p.d)+terms(pv,av,x,z,yv,yv,y.d,dD,a.d)
        B=4*((pv-z)+(av-z))*(av-x)*(pv-x)+(pv-z)*(av-x)**2+(av-z)*(pv-x)**2
        M=(y.d-yv*dD)*(av-yv)**2*(pv-yv)**2*B/(4*yv*yv*(av-pv)**4)
        G-=M
    return -P*G/((x-z)*(x-yv)**2*(z-yv))
def mean(alpha,v,zz,xx,part,word,N,vertical=False,attached=False):
    if attached:return one(alpha,v,zz,xx,part,word,0,vertical=False,attached=True)
    if part=='C':phases=list(range(4))
    elif part=='L':phases=list(range(3))
    else:phases=np.exp(2j*np.pi*(np.arange(N)+0.37)/N).astype(CDT)
    return sum(one(alpha,v,zz,xx,part,word,p,vertical) for p in phases)/len(phases)
def gauss(lo,hi,n):
    g,w=leggauss(n);return np.asarray((lo+hi)/2+(hi-lo)/2*g,dtype=RDT),np.asarray((hi-lo)/2*w,dtype=RDT)
def upper(n,R,tA):
    out=[]
    for lo,hi,end in [(-np.pi/2,np.pi/2,-tA),(np.pi/2,3*np.pi/2,tA)]:
        th,tw=gauss(lo,hi,n);x,xw=gauss(0,end,n);ze=R*np.exp(1j*th).astype(CDT)
        # K=1/4 integral dζ d x′, note oriented x integral and CCW ζ.
        z=ze[:,None]+x[None,:];w=1j*ze[:,None]*tw[:,None]*xw[None,:]/4
        out.append((z.flatten(),np.broadcast_to(x[None,:],z.shape).flatten(),w.flatten()))
    return tuple(np.concatenate([x[k] for x in out])[:,None] for k in range(3))
def run(n=12,N=32,qlow=1e-4,alpha=3,R=0.4,nt=None,onlyL=False):
    if nt is None:nt=n
    r0=1/RDT(4*alpha*alpha);tA=1/RDT(2*alpha);t0=4*r0/(1+r0)**2
    zz,xx,uw=upper(n,R,tA)
    B=tA
    # Whole q^0 Y/C ordinary residue. Each cyclic pure cubic gives identical on-shell ground contraction.
    lead=1/(4*alpha*(zz-xx)*(1-B*zz)*(1-B*xx))
    M=np.sum(uw/( (zz-xx)*(1-B*zz)*(1-B*xx) ))
    print('M=',complex(M), 'R,alpha=',R,alpha,flush=True)
    for word in (1,2):
        vals=[]
        for part,lo,hi in [('L',qlow*r0,r0),('C',t0,1-t0),('R',qlow*r0,r0)]:
            if onlyL and part!='L':continue
            v,vw=gauss(lo,hi,nt); v=v[None,:];vw=vw[None,:]
            f=mean(alpha,v,zz,xx,part,word,N)
            if part=='L':f=f-lead/v
            integ=np.sum(uw*vw*f)*(-1 if part=='R' else 1)
            vals.append(integ)
        if not onlyL:
            for part,t,sgn in [('L',t0,1),('R',1-t0,-1)]:
                diff=(mean(alpha,t,zz,xx,'C',word,N,True)-mean(alpha,r0,zz,xx,part,word,N,True))*sgn
                vals.append(np.sum(uw*diff))
        att=(-2*r0/(1+r0) if word==1 else 2*r0/(1-r0))*M/(4*alpha)
        print('word=',word,'n,N,nt,qmin=',n,N,nt,qlow,'pieces=',[complex(v) for v in vals],'sum=',complex(sum(vals)),'attachedY exact tail=',complex(att),flush=True)
        # audit actual q^0 coefficient and right endpoint gap at one fixed bilocal.
        for rr in [r0*RDT('.001'),r0*RDT('.0001')]:
            ll=mean(alpha,rr,zz,xx,'L',word,N); ar=mean(alpha,rr,zz,xx,'L',word,N,attached=True)
            print('L raw pole',rr,complex(np.sum(uw*rr*ll)), 'attached',complex(np.sum(uw*rr*ar)), 'exact',complex(M/(4*alpha)),flush=True)
            if not onlyL:
                print('R raw pole',complex(np.sum(uw*rr*mean(alpha,rr,zz,xx,'R',word,N))),flush=True)
if __name__=='__main__':
    ALT='--sqrt' in sys.argv
    args=[a for a in sys.argv[1:] if not a.startswith('--')]
    run(int(args[0]) if len(args)>0 else 12,int(args[1]) if len(args)>1 else 32,float(args[2]) if len(args)>2 else 1e-4,R=float(args[3]) if len(args)>3 else .4)
