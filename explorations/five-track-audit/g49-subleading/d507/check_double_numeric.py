import numpy as np
from numpy.polynomial.legendre import leggauss
import sys
RDT=np.longdouble; CDT=np.clongdouble
class J:
    __array_priority__=10000
    def __init__(self,v,d=0): self.v=np.asarray(v,dtype=CDT);self.d=np.asarray(d,dtype=CDT)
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
def geom(alpha,v,part,word,phase,u=0):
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
        if part=='L' and word==2:p=val(TG,[-1,0.5,2][phase])
        else:
            w=(1+4*alpha*alpha*r)/2*phase;p=val(mm(T,f2),w)
            if part=='R':p=val(MR,p)
    ga,gj=(g2,g1) if word==1 else (g1,g2)
    # ga and gj are finite external Möbius germs. g0 at 0 always finite.
    return val(ga,u),deriv(ga,u),gj,val(gj,0),deriv(g0,0),p

def terms(a,p,x,z,y,b,db,dD,dp,vert=False):
    Cb=p*p*db/(a*a*(a-p));Cd=b*p*(b-p)*dD/(a*(a-b)*(a-p));Cv=-b*b*dp/(a*a*(a-b))
    C=Cb+Cd+Cv;Cp=Cb*(-2/a-1/(a-p))+Cd*(-1/a-1/(a-b)-1/(a-p))+Cv*(-2/a-1/(a-b))
    if vert:
        E=1/(y*y*(a-p))+1/(p*(a-y)**2);Ep=-1/(y*y*(a-p)**2)-2/(p*(a-y)**3)
    else:
        E=1/(y*y*(a-p)**2)-1/(p*p*(a-y)**2);Ep=-2/(y*y*(a-p)**3)+2/(p*p*(a-y)**3)
    P=(a-x)**2*(a-z)*(a-y)**4;Pp=2*(a-x)*(a-z)*(a-y)**4+(a-x)**2*(a-y)**4+4*(a-x)**2*(a-z)*(a-y)**3
    return -((Cp*P+C*Pp)*E+2*C*P*Ep)/4

def one(alpha,v,s,part,word,phase,vertical=False,u=0):
    x,ax,g,a,aD,p=geom(alpha,v,part,word,phase,u)
    # all geometric derivatives at fixed source s; source local w=±is
    Z=val(g,1j*s);Y=val(g,-1j*s);F=deriv(g,1j*s).v;H=deriv(g,-1j*s).v
    av=a.v;pv=p.v;xv=x.v;dD=aD.d/aD.v
    out=0
    for zz,yy,ff,hh in [(Z,Y,F,H),(Y,Z,H,F)]:
        z=zz.v;y=yy.v;D=(xv-z)*(xv-y)**2*(z-y)
        for bb,wgt in [(zz,hh),(yy,ff)]:
            b=bb.v;db=bb.d
            if vertical:
                G=terms(av,pv,xv,z,y,b,0,0,1,True)
            else:
                G=terms(av,pv,xv,z,y,b,db,dD,p.d)+terms(pv,av,xv,z,y,b,db,dD,a.d)
                B=4*((pv-z)+(av-z))*(av-xv)*(pv-xv)+(pv-z)*(av-xv)**2+(av-z)*(pv-xv)**2
                M=(db-b*dD)*(av-y)**2*(pv-y)**2*B/(4*y*y*(av-pv)**4)
                G-=M
            out+=1j*s*wgt*G/D
    return -ax.v*out

def mean(alpha,v,s,part,word,N,vertical=False,u=0):
    if part=='C':phases=list(range(4))
    elif part=='L' and word==2:phases=list(range(3))
    else:phases=np.exp(2j*np.pi*(np.arange(N)+0.37)/N).astype(CDT)
    return sum(one(alpha,v,s,part,word,p,vertical,u) for p in phases)/len(phases)

def gauss(lo,hi,n):
    g,w=leggauss(n);return np.asarray((lo+hi)/2+(hi-lo)/2*g,dtype=RDT),np.asarray((hi-lo)/2*w,dtype=RDT)

def leading(alpha,v,part,word,phase,vertical=False,ta=1/6):
    x0,ax0,g,a,aD,p=geom(alpha,v,part,word,phase,0)
    xt,_,_,_,_,_=geom(alpha,v,part,word,phase,ta)
    aj=deriv(g,0).v
    # exact average of dx/(x-a), J weight-one radius aj
    W=aj*np.log((xt.v-a.v)/(x0.v-a.v))/ta
    if vertical:return -1j/2*W/p.v
    return -1j/2*W*(aD.d/aD.v/p.v-p.d/p.v**2)
def mean_lead(alpha,v,part,word,N,vertical=False,ta=1/6):
    if part=='C':phases=list(range(4))
    elif part=='L' and word==2:phases=list(range(3))
    else:phases=np.exp(2j*np.pi*(np.arange(N)+0.37)/N).astype(CDT)
    return sum(leading(alpha,v,part,word,p,vertical,ta) for p in phases)/len(phases)
def run(n=18,N=40,seps=.005,qe=0,alpha=3,smax=1/6):
    ta=RDT(1)/(2*alpha);r0=1/RDT(4*alpha*alpha);t0=4*r0/(1+r0)**2
    s,sw=gauss(seps,smax,n);s=s[:,None,None];sw=sw[:,None,None];u,uw=gauss(0,ta,n);u=u[None,:,None];uw=uw[None,:,None]/ta
    for word in (1,2):
        vals=[];lead=[]
        for part,lo,hi in [('L',qe*r0,r0),('C',t0,1-t0),('R',qe*r0,r0)]:
            vv,vw=gauss(lo,hi,n);v=vv[None,None,:];vw=vw[None,None,:]
            f=mean(alpha,v,s,part,word,N,u=u)
            sign=-1 if part=='R' else 1
            vals.append(np.sum(sw*uw*vw*f/s)*sign)
            lead.append(np.sum(vw*mean_lead(alpha,v,part,word,N,ta=ta))*sign)
        for part,side in [('L',1),('R',-1)]:
            vc=t0 if part=='L' else 1-t0
            diff=side*(mean(alpha,vc,s,'C',word,N,True,u)-mean(alpha,r0,s,part,word,N,True,u))
            vals.append(np.sum(sw*uw*diff/s))
            lead.append(side*(mean_lead(alpha,vc,'C',word,N,True,ta)-mean_lead(alpha,r0,part,word,N,True,ta)))
        total=sum(vals)+seps*sum(lead)
        print('double full A average,word,n,N,seps,qe=',word,n,N,seps,qe,'pieces',list(map(complex,vals)),'lead=',complex(sum(lead)*smax),'full=',complex(total),'actual omitted 1/4 times ta=',complex(total*ta/4),flush=True)
def independent_spots():
    # Independent 45-digit determinant, alternate actual R contour sqrt(q).
    r0=RDT(1)/36;t0=4*r0/(1+r0)**2;s=RDT('.08');u=RDT('.06');v=r0/2
    ref=[[-.0088947402560995377321,.00000038494142239836065,-.0025378720902509831565,-.0001205781568661601250],
         [.0090906125459820222472,.00000066499723299377660,.0004476524963141578969,.0001205571794400130121]]
    for word in (1,2):
        vals=[mean(3,v,s,part,word,48,u=u) for part in ('L','R')]
        vals+=[sg*(mean(3,t,s,'C',word,48,True,u)-mean(3,r0,s,part,word,48,True,u)) for part,t,sg in [('L',t0,1),('R',1-t0,-1)]]
        assert max(abs(x-1j*y) for x,y in zip(vals,ref[word-1]))<1e-12
    print('Independent shifted-A 45-digit tail and finite-join spots PASS',flush=True)
if __name__=='__main__':
    independent_spots()
    run(*[float(v) if i>=2 else int(v) for i,v in enumerate(sys.argv[1:])])
