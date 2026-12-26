# two-scalar flagged cases redone with exact variational equations (jax-free: complex step on the ODE)
import numpy as np
from scipy.integrate import solve_ivp
n=2;d=3;s=np.array([1.,.8])
def run(k,c,ph,L):
    m=-s*(d-s)/2
    U=lambda x,y:-n*d+m[0]*x*x+m[1]*y*y+c[0]*x**4+c[1]*y**4+4*c[2]*x*x*y*y
    dU=lambda x,y:(2*m[0]*x+4*c[0]*x**3+8*c[2]*x*y*y,2*m[1]*y+4*c[1]*y**3+8*c[2]*x*x*y)
    def f(x,y):
        a,b,p1,p2,l,F=y;q=np.exp(l);u=U(a,b);g=dU(a,b);G=1+k*a*a;Gp=2*k*a;D=q*F
        return np.array([p1,p2,(g[0]-p1*u/n)/D+Gp/2*p2*p2,(g[1]/G-p2*u/n)/D-Gp/G*p1*p2,(p1*p1+G*p2*p2)/(2*n),d*F+u/(n*q)])
    eps=1e-30; h=1e-7
    def ini(ph):
        u=U(*ph);g=dU(*ph);G=1+k*ph[0]**2;p=[n*g[0]/u,n*g[1]/(G*u)];N=p[0]**2+G*p[1]**2
        return np.array([ph[0]-h*p[0],ph[1]-h*p[1],p[0],p[1],-h*N/(2*n),-h*u/n+h*h/2*d*u/n]),-u/n
    Y0=[];lC=[]
    for i in (0,1):
        q=np.array(ph,complex);q[i]+=1j*eps;y,C=ini(q);Y0.append(y);lC.append(C)
    y0=np.concatenate([Y0[0].real,Y0[0].imag/eps,Y0[1].imag/eps])
    def rhs(x,z):
        y,v,w=z[:6],z[6:12],z[12:]; A=f(x,y+1j*eps*v);B=f(x,y+1j*eps*w); return np.concatenate([A.real,A.imag/eps,B.imag/eps])
    xs=np.linspace(-1e-6,-L,4000)
    S=solve_ivp(rhs,(-h,-L),y0,method='DOP853',rtol=1e-12,atol=1e-14,t_eval=xs);z=S.y
    det=z[6]*z[13]-z[7]*z[12]
    b=np.exp(xs[-1]);al=lambda o,i:((d-s[i])*z[o+i,-1]-z[o+2+i,-1])/((d-2*s[i])*b**s[i])
    J=np.array([[al(6,0),al(12,0)],[al(6,1),al(12,1)]]);a=np.array([al(0,0),al(0,1)])
    fr=z[5,-1]/np.exp(z[4,-1]);C=lC[0].real
    gT=np.array([lC[i].imag/eps/C-.5*(z[o+5,-1]/z[5,-1]-z[o+4,-1]) for i,o in((0,6),(1,12))])
    cs=(1-gT@np.linalg.solve(J,s*a))/n; bd=C/fr/(2*n)-(n-1)/(2*n)
    nz=xs[1:][det[1:]*det[:-1]<0]
    return cs,bd,np.linalg.det(J),nz,a
if __name__=='__main__':
  for P in [(0.20884787088741388,[0.06553655,-0.16829864,0.0819382],[1.27709189,2.49612693]),(0.163765357837072,[0.04982394,-0.04885272,0.03943826],[2.27570709,1.81896141])]:
    for L in (7,9,12,15,18): print(L,run(*P,L))
