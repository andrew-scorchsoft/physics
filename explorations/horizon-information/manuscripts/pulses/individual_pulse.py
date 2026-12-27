"""One pulse whose reflected fraction, read as it stops, grows with its own gravity.
Spectral evolution of the compact equations (appendix of Gravity 27 version 2), r_h = 1.
Run: python individual_pulse.py (about 20 seconds)."""
import numpy as np
from scipy.integrate import solve_ivp
def cheb(N):
    x=np.cos(np.pi*np.arange(N+1)/N); c=np.r_[2,np.ones(N-1),2]*(-1)**np.arange(N+1)
    X=np.tile(x,(N+1,1)).T; dX=X-X.T; D=np.outer(c,1/c)/(dX+np.eye(N+1)); D-=np.diag(D.sum(1)); return D,x
class Sol:
    def __init__(s,N=70):
        D,x=cheb(N); s.x=(1-x)/2; s.D=-2*D; s.N=N
        s.Int=np.zeros((N+1,N+1)); s.Int[1:,1:]=np.linalg.inv(s.D[1:,1:]) # integral from x=0
    def fields(s,U,Ip,I):
        x=s.x; D=np.exp(-s.Int@(x*U*U/2)); Dm=I-s.Int@((1-x)*D*U*U/4)
        c=(1-x)*D/2-x*Dm; cx=-D/2-Dm; th=Ip+s.Int@(c*U); return D,Dm,c,cx,th
    def run(s,Ip,d,lin=False,rtol=1e-9,atol=1e-13):
        x=s.x
        def f(v,y):
            U,I,M=y[:-2],y[-2],y[-1]; ip=Ip(v)
            if lin: D=np.ones_like(x);Dm=0*x;c=(1-x)/2;cx=-D/2;th=ip+s.Int@(c*U)
            else: D,Dm,c,cx,th=s.fields(U,ip,I)
            dU=c*x*x*(s.D@U)+(x*x*cx+x*c)*U-th
            return np.r_[dU,ip*ip/2,th[-1]**2/2 if lin else 0]
        y=solve_ivp(f,(0,d),np.zeros(s.N+3),method='DOP853',rtol=rtol,atol=atol).y[:,-1]
        U,I=y[:-2],y[-2]
        if lin: Z=.5*np.trapezoid(0*x,x); q=s.Int@((1-x)*U*U/4); return I,q[-1],y[-1]
        D,Dm,c,cx,th=s.fields(U,Ip(d),I)
        # marginal: c=0
        from numpy.polynomial import chebyshev as C
        cc=C.chebfit(2*x-1,c,s.N); r=C.chebroots(np.trim_zeros(cc[:30],'b')); r=r[abs(r.imag)<1e-9].real; r=r[(r>-1)&(r<=1+1e-9)]; X=(r.max()+1)/2
        M=(1/X-1)/2
        # reflected: Z=int_R mu_r dr = int_0^X (1-2mx)U^2/4 dx
        mu=Dm/D; g=(1-x-2*mu*x)*U*U/4; G=C.chebfit(2*x-1,s.Int@g,s.N); Z=C.chebval(2*X-1,G)
        return I,Z,M

if __name__ == "__main__":
    d, c = 3.0, np.array([-0.01, -0.49, 0.03, 1.0])
    k = np.arange(1, 5)
    got = {}
    for N in (50, 80):
        s = Sol(N)
        for I in (1e-6, 0.05, 0.1):
            A = np.sqrt(I / (d / 4 * (c @ c)))
            i, Z, M = s.run(lambda v: A * (c @ np.sin(k * np.pi * v / d)), d, rtol=1e-11, atol=1e-15)
            got[N, I] = Z / i
            print(f"N={N} I={I:g} reflected fraction {Z/i:.6e}, from the mass {1 - M/i:.6e}")
    assert all(abs(got[50, I] / got[80, I] - 1) < 1e-8 for I in (1e-6, 0.05, 0.1))
    assert got[80, 1e-6] < got[80, 0.05] < got[80, 0.1]
