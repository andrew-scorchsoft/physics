"""Causal impulse synthesis, finite-window susceptibility and joint inverse.

Units L=b_h=1. Forward: solve a characteristic initial-boundary value
problem for each canonical wave potential; obtain the thermal covariance
kernels including the momentum pole of the current. Optimisation consumes
only the two kernels. Inversion receives dimensionless cost samples only.
The independent checks then use the known metric and static solutions.
"""
from pathlib import Path
import csv
import numpy as np
from scipy.integrate import solve_ivp, cumulative_trapezoid
from scipy.interpolate import make_interp_spline
from scipy.linalg import solve_toeplitz
from pair import GAMMA, Q, background, fields, C0, A, EPS

STOP=2.5
GRID=(80,160,320,640)



def impulse(V,h):
    """d(2a) = partial_a B(a,a), null coordinates a=(t+z)/2, b=(t-z)/2.

    F=partial_a B = -V(a)/2 - int_0^b V(a-s) B(a,s) ds
    B(a,b)=int_b^a F(w,b) dw. Implicit trapezoid, iterative row solve.
    Only the triangle 0<=b<=a<=STOP enters.
    """
    d=-V.copy()/2
    lastB=np.zeros(1)
    lastF=d[:1]
    for i in range(1,len(V)):
        pred=lastB+h*.5*lastF
        row=np.r_[lastB+h*lastF,0.]
        for _ in range(15):
            g=V[i::-1]*row
            F=np.r_[-V[i]/2,-V[i]/2-np.cumsum(g[:-1]+g[1:])*(.5*h)]
            old=row[:-1].copy()
            row[:-1]=pred+h*.5*F[:-1]
            if np.max(abs(old-row[:-1]))<1e-12:break
        else:raise RuntimeError("Volterra row did not converge")
        lastB,lastF=row,F
        d[i]=F[-1]
    return d


def covariance(Vs,Ve,h,logZprime):
    """Normalised regular kernel parts, sampled at time lag 2 h j."""
    dt=2*h
    ds,de=impulse(Vs,h),impulse(Ve,h)
    stress=.5*np.gradient(ds,dt,edge_order=2)
    current=.25*logZprime-.5*cumulative_trapezoid(de,dx=dt,initial=0.)
    return dt,ds[0],stress,current


def optimise(kernels,steps):
    """One RHS per Toeplitz system. Derivative form uses zero endpoints.
    Electric tests at midpoints include the exact constant static susceptibility.
    """
    dt,contact,shear,current=kernels
    result=[]
    for n in steps:
        matrix=dt*shear[:n-1].copy()
        matrix[0]+=2/dt**2+contact
        if n>2:matrix[1]-=1/dt**2
        s=solve_toeplitz(matrix,np.ones(n-1))
        matrix=dt*current[:n].copy()
        matrix[0]+=1
        p=solve_toeplitz(matrix,np.ones(n))
        result.append([dt*sum(s)/4,dt*sum(p)/4])
    return np.array(result).T  # R/(beta A), P_full/(beta A), Z0=1


def convert(R,Pfull):
    r=2*C0*R
    raw=2*Q**2/C0*Pfull
    assert np.all((0<=raw)&(raw<1))
    return r,raw/(1-raw)


def enclose(r,p,er=0.,ep=0.,raw=False):
    """All monotone paths consistent with independent nodal boxes, start at 0."""
    def levels(v,e,convert=False):
        low=np.maximum.accumulate(np.r_[0.,v-e])
        high=np.r_[0.,np.minimum.accumulate((v+e)[::-1])[::-1]]
        if np.any(low>high):raise ValueError('Empty monotone data box')
        if convert:
            if high[-1]>=1:raise ValueError('Box reaches the static asymptote')
            low,high=low/(1-low),high/(1-high)
        return np.diff(low),np.diff(high)
    rl,rh=levels(r,er)
    pl,ph=levels(p,ep,raw)
    fmin=fmax=Bmin=Bmax=1.
    out=[]
    for a,b,c,d in zip(rl,rh,pl,ph):
        # Largest r as early as possible, smallest p as late as possible.
        fmin*=np.exp(-b/Bmin)
        Bmin+=c*fmin
        Bmax+=d*fmax
        fmax*=np.exp(-a/Bmax)
        out.append([fmin,fmax,Bmin,Bmax])
    return np.array(out).T


def transfer(r,p):
    """Second-order symmetric composition over the piecewise-linear path."""
    f=B=1.
    out=[]
    for dr,dp in zip(np.diff(r,prepend=0),np.diff(p,prepend=0)):
        f*=np.exp(-.5*dr/B)
        B+=f*dp
        f*=np.exp(-.5*dr/B)
        out.append([f,B])
    return np.array(out).T


def generate(epsilon,n):
    z=np.linspace(0,STOP,n+1)
    h=z[1]
    def flow(t,s):
        q,F=background(s[0])
        return q*F
    b=solve_ivp(flow,[0,STOP],[0.],method='DOP853',t_eval=z,rtol=5e-14,atol=1e-15,
                max_step=.01).y[0]
    data=[fields(x,epsilon) for x in b]
    Z,C,f,v=[np.array([s[key] for s in data]) for key in ('Z','C','f','v')]
    q=np.array([background(x)[0] for x in b])
    Vs=v*(A*v*q-(C0-4*b+b**3)*b)
    root=np.sqrt(Z)
    spl=make_interp_spline(z,root,k=5)
    Ve=spl(z,2)/root+Q*Q*b*b*f/Z
    assert abs(spl(0,1))<1.e-6
    return z,b,f,C,Z,Vs,Ve


def check(epsilon,density):
    N=int(STOP*density)
    z,b,f,C,Z,Vs,Ve=generate(epsilon,N)
    h=z[1]
    # One fixed physical grid for testing response convergence plus refined grids.
    steps=np.arange(max(2,density//320),N+1,max(1,density//320))
    steps=np.unique(np.r_[steps[steps>=2],np.arange(density//20,N+1,density//20)])
    kernels=covariance(Vs,Ve,h,0.)
    R,P=optimise(kernels,steps)
    r,p=convert(R,P)
    assert np.all(np.diff(r)>0) and np.all(np.diff(p)>0)
    pred,B=transfer(r,p)
    # Independent reference from static theory on a quintic approximation.
    def integ(values):
        s=make_interp_spline(z,values,k=5).antiderivative()
        return s(z[steps])-s(0)
    realr=C0*integ(b*b)
    realp=Q**2*C0*integ(1/(Z*C*C))
    er=max(abs(r-realr))
    ep=max(abs(p-realp))
    # Use actual errors on the synthetic benchmark, NOT estimates on unknown data.
    lo,hi,L,U=enclose(r,p,er+1e-12,ep+1e-12)
    truth=f[steps]
    assert np.all(lo<=truth+1e-10) and np.all(hi>=truth-1e-10)
    assert np.all(L<=C0/C[steps]+1e-10) and np.all(U>=C0/C[steps]-1e-10)
    raw=p/(1+p)
    correct=realp/(1+realp)
    et=max(abs(raw-correct))
    lraw,hraw,_,_=enclose(r,raw,er+1e-12,et+1e-12,True)
    assert max(lraw-truth)<1.e-10 and max(truth-hraw)<1.e-10
    assert np.all((lraw<=pred)&(pred<=hraw))
    baseline=abs(np.exp(-r)-truth)
    print(epsilon,density, 'r,p,f,B,box,naive',er,ep,max(abs(pred-truth)),
          max(abs(B-C0/C[steps])),max(hi-lo),max(baseline), "t,rawbox",et,max(hraw-lraw))
    m=(steps%(density//20)==0)
    return np.stack([np.full(len(r),epsilon),np.full(len(r),density),z[steps],r,realr,p,
                     realp,pred,truth,B,C0/C[steps],lo,hi,baseline,raw,correct,lraw,hraw],axis=1)[m]


def main():
    allrows=[]
    for d in EPS:
        errors=[]
        for g in GRID:
            rows=check(d,g)
            allrows.extend(rows)
            errors.append(np.max(abs(rows[:,7]-rows[:,8])))
        assert errors[-1]<2e-4 and errors[-1]<errors[0]/20
    with Path(__file__).with_suffix('.csv').open('w',newline='') as dst:
        w=csv.writer(dst,lineterminator='\n')
        w.writerow('epsilon density z r r_true p p_true f_est f_true B_est B_true low high neutral_error t t_true raw_low raw_high'.split())
        w.writerows([[f'{x:.12g}' for x in row] for row in allrows])


if __name__=='__main__':
    main()
