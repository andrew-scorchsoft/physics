# Method 2: direct collocation (scipy solve_bvp) for the LIMITING interior: regular centre -> double-zero horizon.
# t=-ln(x/rs), x=rs-r. Y=(s/sqrt x, p sqrt x, h/x, N/x^2, e) with e=(E-Es)/x, h=b/S. dY/dt = x dY/dr + weights
import numpy as np, sys
from scipy.integrate import solve_bvp
from nh import sols
m2=100.
def Es(rs): return 2*rs*np.sqrt(1+3*rs*rs)
def F(x,Y,rs,g):
    r=rs-x; s=Y[0]*np.sqrt(x);p=Y[1]/np.sqrt(x);h=Y[2]*x;N=Y[3]*x*x;E=Es(rs)+Y[4]*x
    dl=r/4*(p*p+(g*h*s/N)**2)
    dN=(1-N)/r+3*r-r/4*(N*p*p+m2*s*s+(g*h*s)**2/N+(E/r**2)**2)
    dp=(m2-(g*h)**2/N)*s/N-p*(2/r+dN/N+dl)
    dh=E/r**2-h*dl; dE=(r*g)**2*h*s/N*s
    return np.array([np.sqrt(x)*p+Y[0]/2, x*np.sqrt(x)*dp-Y[1]/2, dh+Y[2], dN/x+2*Y[3], dE+Y[4]])
def fixed(q,rs):
    g=10*q; S=[z for z in sols(q,rs) if z[0]<=2.0001]
    if not S: raise ValueError("no throat")
    k,u,n,c2=S[0]; c=np.sqrt(c2); h1=np.sqrt(u*n)/g
    return np.array([c,-c/2,h1,n,-(rs*g)**2*h1*c2/n]),k
def modes(q,rs):
    Y,k=fixed(q,rs); g=10*q; x=1e-9*rs; J=np.zeros((5,5))
    # use the exact x->0 autonomous limit by extrapolating numerically
    for j in range(5):
        d=np.zeros(5); d[j]=1e-3*max(abs(Y[j]),1e-3)
        J[:,j]=(Fz(Y+d,rs,g)-Fz(Y-d,rs,g))/(2*d[j])
    w,V=np.linalg.eig(J.T); return Y,k,w,V,J
def Fz(Y,rs,g): # x->0 limit, written out
    c,p,h,n,e=Y; r=rs; dl=r/4*(p*p+(g*h*c/n)**2) # times 1/x
    dN=(2/r**2-0+0)*0
    En=Es(r)
    # coefficient of x in dN/dr: r=rs-x
    dN=1/r**2-3-3*En**2/(4*r**4)-(2*En*e)/(4*r**3)-r/4*(n*p*p+m2*c*c+(g*h*c)**2/n)
    dp=(m2-(g*h)**2/n)*c/n-p*(dN/n+dl)
    dh=En/r**2-h*dl; dE=(r*g)**2*h*c*c/n
    return np.array([p+c/2,dp-p/2,dh+h,dN+2*n,dE+e])

def ends(q,s0,w,rs,T=9.,tol=1e-8,guess=None,verbose=0):
    """solve; returns sol, rs, s0, h0. unknown parameters: rs"""
    import subprocess
    g=10*q; t=np.linspace(0,T,400); t0=1e-3
    tt=np.concatenate([[t0],np.linspace(0.01,T,500)])
    if guess is None:
        out=subprocess.run(['./prof',str(q),repr(s0),repr(w),'1e-11'],capture_output=True,text=True).stdout
        a=np.array([[float(z) for z in l.split()] for l in out.split('\n') if l])
        r,s,pp,b,E,mu,lS,N=a.T; h=b*np.exp(-lS); i=np.argmin(np.where(r<1.5*rs,N,9)); 
        xx=rs*np.exp(-tt); rr=rs-xx
        Yg=np.array([np.interp(rr,r,s)/np.sqrt(xx),np.interp(rr,r,pp)*np.sqrt(xx),np.interp(rr,r,h)/xx,np.interp(rr,r,N)/xx**2,(np.interp(rr,r,E)-Es(rs))/xx])
        Yf=fixed(q,max(rs,guess_min(q)))[0]; cut=np.sqrt(max(N[i],1e-12)/Yf[3])*6
        wgt=1/(1+(cut/xx)**2); Yg=Yg*wgt+(1-wgt)*Yf[:,None]
    else: tg,Yg0=guess; Yg=np.array([np.interp(tt,tg,y) for y in Yg0])
    def rhs(t,Y,P): return F(P[0]*np.exp(-t),Y,P[0],g)
    def bc(A,B,P):
        rs=P[0]; x=rs*np.exp(-t0); r=rs-x
        s=A[0]*np.sqrt(x);p=A[1]/np.sqrt(x);h=A[2]*x;N=A[3]*x*x;E=Es(rs)+A[4]*x
        cc=(m2-(g*h)**2)*s; rho=m2*s*s+(g*h*s)**2
        o=[p-cc*r/3,(E-g*g*h*s*s*r**3/3),(N-1-r*r+r*r*rho/12)]
        try: Ys,k,ww,V,J=modes(q,rs)
        except TypeError: return np.array(o+[1e3]*3)
        idx=np.argsort(-ww.real)[:3]
        return np.array(o+[ (V[:,j].real@((B-Ys)))/np.linalg.norm(V[:,j].real*np.abs(Ys)) for j in idx])
    sol=solve_bvp(rhs,bc,tt,Yg,p=[rs],tol=tol,max_nodes=40000,verbose=verbose)
    A=sol.y[:,0]; x=sol.p[0]*np.exp(-t0)
    return sol,sol.p[0],A[0]*np.sqrt(x),g*A[2]*x/10
def rM(M):
    return max(z.real for z in np.roots([2,0,1,-M/10]) if abs(z.imag)<1e-9)
def guess_min(q):
    G=400*q*q; r=np.roots([609-3*G,103-G+0,.25]); return max(np.sqrt(z.real) for z in r if z.real>0)*1.002
if __name__=='__main__':
    import glob
    from anal import load
    for q in sys.argv[1:]:
        f='../out/'+('main_' if float(q)>.5845 else 'reddn_')+q+'.txt'; a=load(f)[-1]
        qq=float(q); r=max(rM(a[2]),guess_min(qq))
        for T in (4.,6.,8.,11.):
            sol,rs,s0,w=ends(qq,a[0],a[1],r,T)
            k=fixed(qq,rs)[1]
            print(q,'T',T,sol.status,'r*=%.7f M*=%.6f N*=%.6f s0=%.8f w=%.8f k=%.4f  rBF=%.5f | walk s0 %.8f w %.8f M %.5f'%(rs,10*(rs+2*rs**3),2.5*Es(rs)/qq,s0,w,k,guess_min(qq)/1.002,a[0],a[1],a[2]),flush=True)
