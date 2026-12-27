"""Referee checks for Gravity 27 (Schwarzschild exterior, r_h=1). About one minute.

1. s-wave transmission probability Gamma(w) -> 4 w^2.
2. Forward linear evolution (incident I' prescribed, horizon derivative read off;
   the paper solves the inverse problem). Shows what happens if the marginal mass
   is read a little AFTER the pulse has ended.  phi(v,x), x=1/r:
     phi_v = x u - (x/2) int_0^x phi + x^2(1-x)/2 phi_x - x(1-x)/2 phi.
3. Finite-duration infimum rho(d) from the singular values of the forward map.
4. Coupled equations at finite amplitude, own discretisation: M(T)/I(T) >= rho(T).
"""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from scipy.linalg import expm, toeplitz, svdvals
k=brentq(lambda z:np.sin(z)-z*np.cos(z),4,4.7)

def gamma(w):
    # outgoing-at-horizon normalised solution psi=e^{-iw r*}; integrate in r*
    # psi''+(w^2-V)psi=0, V=f/r^3. Use log variable y=log(r-1) near horizon, then r.
    def rhs(r,Y):
        f=1-1/r; psi,dp=Y          # dp=dpsi/dr*
        return [dp/f,(-(w*w)+f/r**3)*psi/f]
    e=1e-7; f0=e
    s=solve_ivp(lambda y,Y:[np.exp(y)*z for z in rhs(1+np.exp(y),Y)],(np.log(e),np.log(400/w)),
                [1+0j,-1j*w],method='DOP853',rtol=1e-10,atol=1e-13)
    psi,dp=s.y[:,-1]
    ain=(psi+1j*dp/w)/2   # coefficient of e^{-iw r*}
    return 1/abs(ain)**2

def generator(n,p=3):
    y=np.linspace(0,1,n+1); x=y**p
    M=np.zeros((n+1,n+1)); h=np.diff(x)
    for i in range(1,n+1):
        w=np.zeros(n+1); w[:i]+=h[:i]/2; w[1:i+1]+=h[:i]/2
        M[i]-=x[i]/2*w
        M[i,i]-=x[i]*(1-x[i])/2
        s=x[i]**2*(1-x[i])/2
        if i<n-1:   # second-order upwind, information comes from larger x
            a,b=x[i+1]-x[i],x[i+2]-x[i]
            c1=b/(a*(b-a)); c2=-a/(b*(b-a))
            M[i,i+1]+=s*c1; M[i,i+2]+=s*c2; M[i,i]-=s*(c1+c2)
        elif i==n-1:
            M[i,i+1]+=s/h[i]; M[i,i]-=s/h[i]
    return x,M

def run(u,d,times,n=300,m=4000):
    # Radau IIA (2-stage, order 3) with fixed steps; one factorisation per segment.
    x,M=generator(n); N=n+1; Id=np.eye(N)
    A=np.array([[5/12,-1/12],[3/4,1/4]]); c=np.array([1/3,1.]); bw=np.array([3/4,1/4])
    def seg(v0,v1,ph,E,on,m):
        h=(v1-v0)/m
        S=np.linalg.inv(np.eye(2*N)-h*np.kron(A,M))
        for j in range(m):
            v=v0+j*h
            uu=[u(min((v+ci*h)/d,1.)) if on else 0. for ci in c]
            b=np.r_[M@ph+x*uu[0],M@ph+x*uu[1]]
            K=S@b
            E+=h*(bw[0]*K[N-1]**2+bw[1]*K[-1]**2)
            ph=ph+h*(bw[0]*K[:N]+bw[1]*K[N:])
        return ph,E
    ph,E=seg(0,d,np.zeros(N),0.,True,m); out=[E]; v=d
    for t in times:
        ph,E=seg(v,t,ph,E,False,400); v=t; out.append(E)
    tt=np.linspace(0,1,20001); E=np.trapezoid(u(tt)**2,tt)*d
    return np.array(out)/E*d*d

def rho(d,N=600,n=200):
    x,M=generator(n); h=d/N
    A=np.zeros((n+2,n+2)); A[:-1,:-1]=M; A[:-1,-1]=x     # append constant input
    s=np.zeros(n+2); s[-1]=1
    s=expm(A*h/2)@s; E=expm(A*h); r=[]
    for j in range(N): r.append(M[-1]@s[:-1]+1); s=E@s   # step response of a at midpoints
    r=np.array(r); c=np.r_[r[0],np.diff(r)]
    return svdvals(toeplitz(c,np.zeros(N)))[-1]**2

def coupled(A,T,n,power=2):
    y=np.linspace(0,1,n+1); x=y**power; h=np.diff(x)
    cum=lambda g: np.r_[0,np.cumsum((g[1:]+g[:-1])/2*h)]
    a=np.r_[h,np.nan][:n-1]; b=(x[2:]-x[:-2]); c1=b/(a*(b-a)); c2=-a/(b*(b-a))
    u=lambda v:A*np.sin(np.pi*v/2/T); Iv=lambda v:A*A/4*(v-T/np.pi*np.sin(np.pi*v/T))
    def con(v,U):
        D=np.exp(-cum(x*U*U/2)); Dm=Iv(v)-cum((1-x)*D*U*U/4)
        c=(1-x)*D/2-x*Dm; return D,Dm/D,c,u(v)+cum(c*U)
    def f(v,U):
        D,mu,c,th=con(v,U); cx=-D/2-D*mu; s=c*x*x
        up=np.zeros(n+1); up[:-2]=c1*(U[1:-1]-U[:-2])+c2*(U[2:]-U[:-2]); up[-2]=(U[-1]-U[-2])/h[-1]
        dn=np.zeros(n+1); dn[1:]=(U[1:]-U[:-1])/h; dn[2:]=dn[2:]+ (dn[2:]-dn[1:-1])*h[1:]/(h[1:]+h[:-1])
        return s*np.where(s>=0,up,dn)+(x*x*cx+x*c)*U-th
    U=np.zeros(n+1); m=int(max(400,.1*T*n,3*T*A*n)); dt=T/m; flux=0; fl=[]
    def tube(v,U):
        D,mu,c,th=con(v,U); F=x*(1+2*mu)-1
        if F[-1]<=1e-13: return 1.,th[-1]**2/2/D[-1]
        i=np.argmax(F>0); w=-F[i-1]/(F[i]-F[i-1]); g=lambda z:z[i-1]+w*(z[i]-z[i-1])
        return 1/g(x),g(th)**2/2/g(D)
    fl.append(0.)
    for j in range(m):
        v=j*dt;k1=f(v,U);k2=f(v+dt/2,U+dt/2*k1);k3=f(v+dt/2,U+dt/2*k2);k4=f(v+dt,U+dt*k3)
        U=U+dt/6*(k1+2*k2+2*k3+k4); R,q=tube(v+dt,U); fl.append(q)
    M=(R-1)/2; Mf=dt*(sum(fl)-fl[-1]/2)
    return Iv(T),M/Iv(T),Mf/Iv(T)

if __name__=="__main__":
    print("Gamma/(4w^2):",[(w,round(float(gamma(w)/(4*w*w)),4)) for w in (.1,.03,.01,.003)])
    print("pi^2",np.pi**2,"4k^2",4*k*k,"16pi^2",16*np.pi**2)
    print("d^2*fraction read at v = d, d+1, d+5, d+20, 2d, 5d; input vanishes after d")
    prof={"paper's zero-mean optimum":lambda t:np.cos(k*(1-t))-np.cos(k),
          "sin(2 pi t)":lambda t:np.sin(2*np.pi*t)}
    for name,u in prof.items():
        for d in (100,1000,10000):
            for n in (150,300):
                print(" ",name,d,n,np.round(run(u,d,[d+1,d+5,d+20,2*d,5*d],n),2))
    print("d, rho (300 and 600 cells), (1+d/pi)^-2, exp(-d/4), d^2 rho")
    for d in (.5,1,2,4,12,13,60,300):
        a,b=rho(d,300),rho(d,600)
        print(" ",d,*(f"{z:.6f}" for z in (a,b,(1+d/np.pi)**-2,np.exp(-d/4),d*d*b)))
    print("coupled runs: amplitude, [I(T), M/I by tube radius, M/I by tube flux] at n=200, 400")
    for T in (4,12,60):
        print(" T",T,"rho",round(rho(T,500),6))
        for A in (.01,.1,.3,.6):
            print("   ",A,*(np.round(coupled(A,T,n),6) for n in (200,400)))
