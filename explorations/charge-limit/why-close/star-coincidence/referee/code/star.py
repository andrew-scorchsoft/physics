# referee's own code: Chebyshev collocation in x (r=tan x), h eliminated via w=eA/h
import os
os.environ["OPENBLAS_NUM_THREADS"]="1"
import numpy as np
def cheb(N,L):
    j=np.arange(N+1);z=np.cos(np.pi*j/N);c=np.r_[2,np.ones(N-1),2]*(-1.)**j
    X=np.tile(z,(N+1,1)).T;dX=X-X.T;D=np.outer(c,1/c)/(dX+np.eye(N+1));D-=np.diag(D.sum(1))
    x=L*(1-z)/2
    return x,-2/L*D
class Star:
    def __init__(s,d,Delta,N=60):
        s.d,s.De,s.N=d,Delta,N
        s.x,s.D=cheb(N,np.pi/2);s.D2=s.D@s.D;s.n=N+1
        s.s=np.sin(s.x);s.c=np.cos(s.x);s.c[-1]=0.;s.m2=Delta*(Delta-d)
    def loc(s,p,p1,p2,q,q1,k,k1,w,w1,e):
        d,De,S,C,m2=s.d,s.De,s.s,s.c,s.m2
        f=1-k*S**2*C**d
        fp=-(k1*S**2*C**d+k*(2*S*C**(d+1)-d*S**3*C**(d-1)))
        dc=C*p1-De*S*p          # phi_x=c^(De-1) dc
        H=2/(d-1)*S*(C**(2*De-1)*dc**2+C**(2*De+1)*w**2*p**2/f**2)
        R1=S*C*p2+p1*((d-1)-2*De*S**2+S*C*(fp/f+H))+p*(S*C*(w**2/f**2-De**2-m2*k*S**2*C**(d-2)/f)-De*S**2*(fp/f+H))
        R2=S*q1+d*C*q-2*e*C**(2*De+1-d)*p**2*w/f
        R3=S*k1+d*C*k-2/(d-1)*(.5*q**2*S**2*C**(d-3)+C**(2*De-d-1)*(f*dc**2+w**2*C**2*p**2/f+m2*p**2))
        R4=w1-e*q*S*C**(d-3)+w*H
        return R1,R2,R3,R4
    def args(s,u):
        n=s.n;p,q,k,w=[u[i*n:(i+1)*n] for i in range(4)]
        D=s.D
        return [p,D@p,s.D2@p,q,D@q,k,D@k,w,D@w,u[-1]]
    def FJ(s,u,p0,w0):
        n=s.n;a=s.args(u);F=np.concatenate(s.loc(*a)+(np.array([0.]),))
        J=np.zeros((4*n+1,4*n+1));I=np.eye(n)
        ops=[(0,I),(0,s.D),(0,s.D2),(1,I),(1,s.D),(2,I),(2,s.D),(3,I),(3,s.D),(None,None)]
        h=1e-30
        for i,(v,O) in enumerate(ops):
            b=list(a);b[i]=b[i]+1j*h
            R=[np.broadcast_to(np.imag(r)/h,(n,)) for r in s.loc(*b)]
            for r in range(4):
                if v is None:J[r*n:(r+1)*n,-1]=R[r]
                else:J[r*n:(r+1)*n,v*n:(v+1)*n]+=R[r][:,None]*O
        F[-1]=u[0]-p0;J[-1]=0;J[-1,0]=1
        F[3*n]=u[3*n]-w0;J[3*n]=0;J[3*n,3*n]=1
        return F,J
    def solve(s,u,p0,w0,tol=1e-11,itmax=30):
        for it in range(itmax):
            F,J=s.FJ(u,p0,w0);du=np.linalg.solve(J,-F)
            t=min(1.,.5/np.max(np.abs(du)/(1+np.abs(u))));u=u+t*du
            if np.max(np.abs(du)/(1+np.abs(u)))<tol and t==1:break
        else:raise RuntimeError("noconv %g"%np.max(np.abs(du)))
        _,J=s.FJ(u,p0,w0)
        B=np.zeros((len(u),2));B[-1,0]=1;B[3*s.n,1]=1
        T=np.linalg.solve(J,B)  # du/dp0, du/dw0
        return u,T
    def guess(s,p0,e):
        n=s.n;return np.concatenate([p0*np.ones(n),np.zeros(n),np.zeros(n),s.De*np.ones(n),[e]])
    def bal(s): return s.De*np.sqrt((s.d-2)/(s.d-1))
    def obs(s,u):
        n=s.n;a=s.args(u);S,C,d,De=s.s,s.c,s.d,s.De
        p,p1,_,q,_,k,_,w,_,e=a;f=1-k*S**2*C**d;dc=C*p1-De*S*p
        H=2/(d-1)*S*(C**(2*De-1)*dc**2+C**(2*De+1)*w**2*p**2/f**2)
        A=s.D.copy();A[0]=0;A[0,0]=1;b=H.copy();b[0]=0;lh=np.linalg.solve(A,b)
        return dict(e2=e*e,p0=p[0],w0=w[0],q=q[-1]/(d-2),m=k[-1],emu=w[-1],gtt0=np.exp(-2*lh[-1]),fmin=f.min())
