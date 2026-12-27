# second method: 4th-order collocation (scipy solve_bvp) on the whole interval, outer radius free
from lib import *
import sys,time
from scipy.integrate import solve_bvp
from trace import trace,folds
def eos(w):
    w=np.maximum(w,1.);u2=w*w-1;u=np.sqrt(u2);n=u*u2/3
    E=np.where(u<.08,u*u2*(1/3+u2*(1/10+u2*(-1/56+u2/144))),(w*u*(2*w*w-1)-np.arccosh(w))/8)
    P=np.where(u<.08,u*u2*u2*(1/15+u2*(-1/42+u2/72)),w*n-E);return n,E,P
Y0=.01;S=8.
def rhs(Y,x,b):
    # Y: tau,sig,X=chi-ln y handled outside -> use C1=chi ; Y=(tau,sig,chi,t,s,c,A,e2)
    t,s,c,A,e2=Y[3],Y[4],Y[5],Y[6],Y[7];Ri=np.exp(-2*Y[1]);th=t+s+c;E1=A*A*Ri;E2=e2*e2;n,E,P=eos(x*A)
    return np.array([t,s,c,-t*th-Ri+3+E1+E2+.5*b*(E+3*P),-s*th-Ri+3+E1-E2-.5*b*(E-P),-c*th+3-E1-E2-.5*b*(E-P),e2-A*t,-e2*(s+c)+.5*b*x*n])
def axis(lR,A0,x,b,y=Y0):
    R0=np.exp(lR);n,E,P=eos(x*A0);E1=A0*A0/R0;rt=-1/R0+3+E1+.5*b*(E+3*P);rs=-1/R0+3+E1-.5*b*(E-P);rc=3-E1-.5*b*(E-P)
    q=.5*b*x*n;t2=rt/2;s2=rs/2;c2=(rc-t2-s2)/6
    return np.array([t2*y*y/2,.5*lR+s2*y*y/2,np.log(y)+c2*y*y,t2*y,s2*y,1/y+2*c2*y,A0+(q/4-A0*t2/2)*y*y,q*y/2])
def solve(x,b,cond,s,Y,p,tol=1e-8,maxn=20000):
    f=lambda s,Y,p:rhs(Y,x,b)*(p[2]-Y0)
    def bc(ya,yb,p):
        a=(yb[6]+yb[7])*np.exp(yb[2])   # a_phys = (a+a')/sqrtT*sqrtC
        return np.concatenate([ya-axis(p[0],p[1],x,b),[yb[1]-S,2*(yb[1]-yb[2])-np.exp(-2*S)*1.0,cond(a,p)]])
    r=solve_bvp(f,bc,s,Y,p,tol=tol,max_nodes=maxn);r.a=(r.y[6,-1]+r.y[7,-1])*np.exp(r.y[2,-1]);return r
def start(R0,A0,x,b):
    o,T=shoot(R0,A0,x,b,1e-10,S,True);T=T[T[:,0]>Y0]
    st=np.exp(T[:,1]);Y=np.array([T[:,1],T[:,2],T[:,3],T[:,4],T[:,5],T[:,6],T[:,7]/st,T[:,8]/st])
    k=np.arange(0,len(T),max(1,len(T)//250));k=np.unique(np.append(k,len(T)-1));T=T[k];Y=Y[:,k]
    y=np.concatenate([[Y0],T[:,0]]);Y=np.column_stack([axis(np.log(R0),A0,x,b),Y]);L=y[-1]
    return (y-Y0)/(L-Y0),Y,np.array([np.log(R0),A0,L])
def ext(r,frac=1.):return r.x,r.y,r.p
