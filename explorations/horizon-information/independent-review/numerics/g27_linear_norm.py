"""G27: actual L2 operator norm of K_d (horizon derivative -> incident derivative).

Independent route.  Schwarzschild r_h=1.  The inverse problem is invariant under
v-translation, so K_d is a causal convolution, K_d a = a + k*a on [0,d].  One
scalar function k(v) therefore fixes every K_d.
  k(v) = (1/2) int_0^1 x psi dx,  psi the response to a unit step horizon trace.
Kernel route A: Chebyshev collocation (exponential map in x=1/r), Radau in v.
Kernel route B: Laplace transform; k^(s)=X(0)/X(1)-1 with X the solution regular at
the horizon of (s X + w0 X')' = -x X/2, found from its Frobenius series and a
complex-r ODE, inverted by Abate-Whitt Euler summation.
Norm: piecewise-constant Galerkin (Toeplitz, FFT) + Lanczos + Richardson.
"""
import numpy as np, sys, json
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline
from scipy.sparse.linalg import LinearOperator, eigsh
np.seterr(all='ignore')

def cheb(N):
    th=np.pi*np.arange(N+1)/N; y=np.cos(th)
    c=np.r_[2,np.ones(N-1),2]*(-1)**np.arange(N+1)
    Y=np.tile(y,(N+1,1)).T; dY=Y-Y.T
    D=np.outer(c,1/c)/(dY+np.eye(N+1)); D-=np.diag(D.sum(1))
    return y,D
def kernel_table(vmax=2e4,N=150,beta=13.,rtol=1e-10):
    y,D=cheb(N); u=(y+1)/2; Du=2*D                 # u in [1..0]
    E=np.expm1(beta); x=np.expm1(beta*u)/E; xu=beta*np.exp(beta*u)/E
    Dx=Du/xu[:,None]
    # integration matrix Q f = int_x^1 f dx, from inverting d/du with f(u=1)=0
    A=Du[1:,1:]; Q=np.zeros((N+1,N+1)); Q[1:,1:]=-np.linalg.inv(A)
    # (int_u^1 f xu du) : derivative = -f xu
    wt=xu
    Qx=np.zeros((N+1,N+1)); B=np.linalg.inv(A)
    Qx[1:,1:]=-B*wt[1:][None,:]
    Qx[1:,0]=0
    # restore dependence on f(u=1): F'=-(f xu); D[1:,0]*F(1)=0 so equations at rows 1: are complete
    # row 0 equation not needed
    L=np.diag(.5*x**2*(1-x))@Dx-np.diag(.5*x*(1-x))+np.diag(x/2)@Qx
    kvec=.5*Qx[-1]
    M=np.zeros((N+3,N+3)); M[:N+1,:N+1]=L; M[N+1,:N+1]=kvec; M[N+2,N+1]=1
    y0=np.r_[x,0,0]
    t=np.expm1(np.linspace(0,np.log1p(vmax),4001)); t[-1]=vmax
    s=solve_ivp(lambda v,z:M@z,(0,vmax),y0,method='Radau',jac=M,t_eval=t,rtol=rtol,atol=1e-13)
    k=kvec@s.y[:N+1]
    return t,k,s.y[N+1],s.y[N+2]
def k2fun(tab):
    t,k,k1,k2=tab; L=np.log1p(t)
    cs=CubicSpline(L[1:],np.log(k2[1:])); lo=t[1]
    def f(v):
        v=np.asarray(v,float); o=np.empty_like(v); s=v<lo
        o[s]=k[0]*v[s]**2/2; o[~s]=np.exp(cs(np.log1p(v[~s]))); return o
    return f
def norm(K2,d,N,zero=False,vec=False):
    h=d/N; j=np.arange(N)
    a=K2(j*h); b=K2((j+1)*h); c=np.where(j>0,K2(np.abs(j-1)*h),0.)
    T=(b-2*a+c)/h; T[0]=K2(np.array([h]))[0]/h
    T[0]+=1
    F=np.fft.rfft(T,2*N)
    K=lambda z:np.fft.irfft(F*np.fft.rfft(z,2*N),2*N)[:N]
    Kt=lambda z:K(z[::-1])[::-1]
    if zero:
        q=Kt(np.ones(N)); q/=np.linalg.norm(q); P=lambda z:z-q*(q@z)
    else: P=lambda z:z
    op=LinearOperator((N,N),matvec=lambda z:P(Kt(K(P(z.ravel())))),dtype=float)
    w,V=eigsh(op,k=1,which='LA',tol=1e-13,v0=np.sin(np.pi*(j+.5)/N/2)+.1*np.cos(9*j/N))
    if vec: return np.sqrt(w[0]),V[:,0],K(V[:,0])
    return np.sqrt(w[0])
if __name__=='__main__':
    tabs=[kernel_table(N=200,beta=11.,rtol=1e-9),kernel_table(N=300,beta=11.,rtol=1e-9),kernel_table(N=400,beta=12.,rtol=1e-9)]
    for v in (1e-9,.5,1,3,10,30,100,1000,1e4):
        print('k(%g)'%v,*['%.10f'%np.interp(np.log1p(v),np.log1p(t[0]),t[1]) for t in tabs])
    K2=[k2fun(t) for t in tabs]
    print('    d    d^2rho_h  d^2rho_h/2 Richardson otherkern | bound  | zero-end: h/2 Rich otherkern')
    for d in (.1,1,3,10,30,100,300,1000,3000,10000):
        N=4096 if d<=1000 else 16384
        out=[]
        for z in (False,True):
            r=[d*d/norm(K2[1],d,n,z)**2 for n in (N,2*N)]
            ro=[d*d/norm(K2[2],d,n,z)**2 for n in (N,2*N)]
            out+=[r[0],r[1],(4*r[1]-r[0])/3,(4*ro[1]-ro[0])/3]
        print('%7g %.7f %.7f %.7f %.7f | %.6f | %.6f %.6f %.6f'%(d,*out[:4],d*d/(1+d/np.pi)**2,*out[5:]))
