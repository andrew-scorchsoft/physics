# second method: collocation, uneven trap, second-order perturbation at the star saddle. L->-(1+dY)X^2, <Y^2>=1
from heavy import *
import math,sys
def k2(d,N,L,A,cs):
    s,u,X,det=findc(d,N,L,A,cs);n=s.n;I=np.eye(n);S=d-2.;K=d+2*u[-1]
    ka=2*S/(S+1);P=u[:n]*math.sqrt(ka);U=u[n:2*n];W=u[2*n:3*n];x=s.x
    o=s.obs(u);Ui=o['Uinf']
    import sympy as sp
    a,p,l,k=sp.symbols('a p l k',positive=True);sS=sp.nsimplify(S);dS=sp.nsimplify(d)
    f=[-p**2*a**((sS+2)/sS),-(k*a**(2/sS)+l*a**((sS+2)/sS))*p,-(2*dS*a**(2/sS-1)+2*k/sS*p**2*a**(2/sS-1)+(sS+2)/sS*l*p**2*a**(2/sS))]
    v=[a,p,l];ev=lambda e:np.broadcast_to(sp.lambdify((a,p,l,k),e)(U,P,W,K),(n,)).astype(float)
    G=[[ev(sp.diff(fi,vj)) for vj in v] for fi in f];H=[[[ev(sp.diff(fi,vi,vj)) for vj in v] for vi in v] for fi in f];Gk=[ev(sp.diff(fi,k)) for fi in f]
    # l=2, w=r^2 v ; v''+(d+3)/x v' = G v
    M=np.zeros((3*n,3*n));b=np.zeros(3*n)
    for i in range(3):
        M[i*n:(i+1)*n,i*n:(i+1)*n]=x[:,None]*s.D2+(d+3)*s.D
        for j in range(3):M[i*n:(i+1)*n,j*n:(j+1)*n]-=np.diag(x*G[i][j])
        r=(i+1)*n-1;M[r]=0
        if i==1:M[r,i*n+n-1]=1
        else:
            M[r,i*n:(i+1)*n]=x[-1]*s.D[-1]/(d+2);M[r,i*n+n-1]+=1
            b[r]=-Ui**(2/S-1) if i==2 else 0
    v2=np.linalg.solve(M,b).reshape(3,n);w=v2*x**2
    # l=0 second order; fix U(0),P(0),W(0) shifts =0; unknown k2 ; drop P(R)=0? use: P2(R)=0 , U2(0)=P2(0)=W2(0)=0
    M=np.zeros((3*n+1,3*n+1));b=np.zeros(3*n+1)
    for i in range(3):
        M[i*n:(i+1)*n,i*n:(i+1)*n]=x[:,None]*s.D2+(d-1)*s.D
        for j in range(3):
            M[i*n:(i+1)*n,j*n:(j+1)*n]-=np.diag(x*G[i][j])
            for m in range(3):b[i*n:(i+1)*n]+=.5*x*H[i][j][m]*w[j]*w[m]
        M[i*n:(i+1)*n,-1]=-x*Gk[i]
    for row,col in((n-1,0),(2*n-1,2*n-1),(3*n-1,2*n),(3*n,n)):M[row]=0;b[row]=0;M[row,col]=1
    sc=1/np.abs(M).max(1);z=np.linalg.solve(M*sc[:,None],b*sc)
    return u[-1],z[-1],v2[:,0]
for d,N,L,A,cs in((3,70,34.,2.,.07),(3,90,40.,2.,.07),(3,80,38.,3.,.07),(4,70,20.,2.,-.09),(4,80,25.,3.,-.09)):
    print(d,N,L,A,*k2(d,N,L,A,cs),flush=True)
