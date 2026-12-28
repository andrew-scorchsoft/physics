# Method 2: two-sided matching for the LIMITING interior (regular centre -> scaling throat).
# unknowns ln s0, ln w, rs, a1, a2 (amplitudes of the two decaying throat modes at x=rs e^-T); 5 matching conditions
import numpy as np, sys, subprocess
from scipy.integrate import solve_ivp
from scipy.optimize import least_squares
from ends import F,Es,modes,fixed,rM,guess_min
from anal import load
m2=100.
def inner(s0,w,g,rm):
    b0=10*w/g; r=1e-3/max(1,w)
    c=(m2-g*g*b0*b0)*s0
    y=[s0+c*r*r/6,c*r/3,b0+g*g*b0*s0*s0*r*r/6,g*g*b0*s0*s0*r**3/3,(-1+0)*0+1+r*r-r*r*(m2+g*g*b0*b0)*s0*s0/12]
    def f(r,y):
        s,p,h,E,N=y; dl=r/4*(p*p+(g*h*s/N)**2)
        dN=(1-N)/r+3*r-r/4*(N*p*p+m2*s*s+(g*h*s)**2/N+(E/r**2)**2)
        return [p,(m2-(g*h)**2/N)*s/N-p*(2/r+dN/N+dl),E/r**2-h*dl,(r*g*s)**2*h/N,dN]
    z=solve_ivp(f,(r,rm),y,method='DOP853',rtol=1e-11,atol=1e-13); return z.y[:,-1]
def outer(rs,a,g,q,rm,T):
    Y,k,w,V,J=modes(q,rs); ww,U=np.linalg.eig(J); i=np.argsort(ww.real)[:2]; 
    U=U.real; Y=Y+sum(a[j]*U[:,i[j]]*np.sign(U[0,i[j]])*abs(Y[0])/abs(U[0,i[j]]) for j in range(2))
    tm=-np.log((rs-rm)/rs)
    z=solve_ivp(lambda t,Y:F(rs*np.exp(-t),Y,rs,g),(T,tm),Y,method='LSODA',rtol=1e-10,atol=1e-12); Y=z.y[:,-1]; x=rs-rm
    return np.array([Y[0]*np.sqrt(x),Y[1]/np.sqrt(x),Y[2]*x,Es(rs)+Y[4]*x,Y[3]*x*x])
def solve(q,s0,w,rs,T,a=(0.,0.),frac=0.7):
    g=10*q
    def res(v):
        rs=v[2]; rm=frac*rs0
        try:
            A=inner(np.exp(v[0]),np.exp(v[1]),g,rm);B=outer(rs,v[3:],g,q,rm,T)
        except Exception as e: return np.full(5,10.)
        return (A-B)/np.array([.3,1,abs(A[2]),abs(A[3]),A[4]])
    rs0=rs
    v0=np.array([np.log(s0),np.log(w),rs,*a])
    lo=[-9,-9,guess_min(q)/1.002*1.00001,-3,-3]
    z=least_squares(res,v0,x_scale=[1e-2,1e-2,1e-2,.1,.1],bounds=(lo,[5,9,99,3,3]),xtol=1e-14,ftol=1e-14,gtol=1e-14,max_nfev=60); return z
def run(q,T=6.,start=None):
    qq=float(q)
    if start is None:
        f='../out/'+('main_' if qq>.5845 else 'reddn_')+q+'.txt'; a=load(f)[-1]; start=(a[0],a[1],max(rM(a[2]),guess_min(qq)*1.002),(-.1,.0))
    z=solve(qq,start[0],start[1],start[2],T,start[3]); v=z.x; rs=v[2]
    k=fixed(qq,rs)[1]
    print(q,'T%g'%T,'cost %.1e'%z.cost,'r*=%.7f M*=%.6f N*=%.6f om=%.5f s0=%.7f w=%.7f k=%.4f a=%.3g,%.3g rBF=%.5f'%(rs,10*(rs+2*rs**3),2.5*Es(rs)/qq,20*qq*np.sqrt(1+3*rs*rs),np.exp(v[0]),np.exp(v[1]),k,v[3],v[4],guess_min(qq)/1.002),flush=True)
    return (np.exp(v[0]),np.exp(v[1]),rs,(v[3],v[4]))
if __name__=='__main__':
    for q in sys.argv[1:]:
        st=None
        for T in (4.,6.,8.): run(q,T)
