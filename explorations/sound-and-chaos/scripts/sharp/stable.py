"""A stable charged state that reproduces the Figure 53 mock readings.

One scalar, AdS4, units M=1 (C0=3). D=1-C/C0 and u=b^2 phi_b^2/4 are cubic
splines in x=b/b_h, stored in stable-state.csv. They fix the whole exterior.
The script checks both readings and the homogeneous scalar block in two ways:
a sum-of-squares certificate and the signature of a discretised quadratic form.
Double precision only. This is a numerical example, not an interval proof.
"""
from pathlib import Path
import csv
import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import BSpline

here=Path(__file__).parent
X1,X2=.3,.93
CELLS,FLOOR=14,.003      # u also contains FLOOR*x^4, so phi is monotone

def load():
    with (here/'stable-state.csv').open() as fh: rows=list(csv.DictReader(fh))
    return [np.array([float(r[k]) for r in rows]) for k in ('D_coefficient','u_coefficient')]

class State:
    def __init__(self,cD,cu):
        knots=np.r_[0,0,0,np.linspace(0,1,CELLS+1),1,1,1]
        # Nonnegative B-spline coefficients give u>0 off the boundary, and
        # increasing ones give D'>0. In the first cell D is linear in x.
        assert cu.min()>=0 and np.diff(cD).min()>0 and cD[0]==0 and not cu[:4].any()
        self.D=BSpline(knots,cD,3); self.D1=self.D.derivative(); self.D2=self.D1.derivative()
        self.s=BSpline(knots,cu,3); self.s1=self.s.derivative()
        # b_h follows from f(b_h)=0: 1=3 b_h^3 int (1-D)x^2/q dx.
        r=solve_ivp(lambda x,y:[self.u(x)/x if x else 0,3*(1-self.D(x))*x*x*np.exp(-y[0])],[0,1],[0,0],dense_output=True,**ode)
        self.bh=r.y[1,-1]**(-1/3); self.sol=r.sol; self.qh=np.exp(r.y[0,-1])
    def u(self,x): return self.s(x)+FLOOR*x**4
    def u1(self,x): return self.s1(x)+4*FLOOR*x**3
    def q(self,x): return np.exp(self.sol(x)[0])
    def f(self,x): return 1-self.bh**3*self.sol(x)[1]
    def A(self,x): return 3*((1-self.D(x))*(1+self.u(x))+x*self.D1(x))
    def A1(self,x): return 3*(-self.D1(x)*self.u(x)+(1-self.D(x))*self.u1(x)+x*self.D2(x))
    def kappa(self,x): return 2*self.q(x)*self.f(x)*self.u(x)/(self.bh**3*x*x)
    def readings(self):
        # w=s^(1/3) removes the endpoint singularity of dY^(-2/3) ds.
        def rhs(w,y):
            b=y[0]; g=(w/b)**2 if w>1e-6 else 1.
            return [self.q(b/self.bh)*self.f(b/self.bh)*g,g]
        ends=[(-np.log(1-X))**(1/3) for X in (X1,X2)]
        return solve_ivp(rhs,[0,ends[1]],[0,0],t_eval=ends,max_step=.01,**ode).y[1]

ode=dict(method='DOP853',rtol=1e-11,atol=1e-13)

def certificate(S):
    # g'=-A'-g^2/kappa from g=0. If g stays finite and ends >=0 the energy
    # is a sum of squares. Use x=1-exp(-t) because kappa vanishes at x=1.
    def rhs(t,g):
        d=np.exp(-t); x=1-d
        return [d*(-S.A1(x)-g[0]**2/S.kappa(x))]
    r=solve_ivp(rhs,[1e-3,20],[0.],method='Radau',rtol=1e-9,atol=1e-11,max_step=.01)
    # A'(1)<0 pushes g up from zero, so it cannot change sign on the tail.
    assert r.success and S.A1(1.)<0
    return -np.expm1(-r.t),r.y[0]

def negative(S,N):
    # Sign count of the pivots of the finite element form with N cells.
    x=np.linspace(0,1,N+1); c=(x[1:]+x[:-1])/2
    A,k=S.A(c),S.kappa(c)*N
    d=np.r_[3-A[0],A[:-1]-A[1:],0.]; d[:-1]+=k; d[1:]+=k
    p=d[0]; count=int(p<0)
    for a,b in zip(d[1:],k):
        p=a-b*b/p; count+=p<0
    return int(count)

def main():
    S=State(*load()); x=np.linspace(1e-3,1,4001)
    with (here/'area.csv').open() as fh: mock=list(csv.DictReader(fh))[-1]
    want=[float(mock[k]) for k in ('tau1','tau2')]
    got=S.readings(); miss=np.abs(got-want).max()
    assert miss<1e-8
    y=S.bh**3; H=1/(1-S.D(1.)); area=y**(-2/3)
    # Stability input (2) evaluated directly.
    c=(x[1:]+x[:-1])/2; m=-np.sum(S.D(c)*np.diff(S.f(x)))
    slack=y-S.qh*H*H*(1-5*m/3)
    xs,g=certificate(S)
    count=[negative(S,N) for N in (2000,8000,32000)]
    # Reconstructed coupling and potential.
    b=S.bh*x; C=3*(1-S.D(x)); Q2Z=3*S.D1(x)/S.bh*S.q(x)          # Q^2/Z
    U=2*S.q(x)*b**3*(-C-(3-S.u(x))*S.q(x)*S.f(x)/b**3)-Q2Z*b**4/2
    zratio=Q2Z.max()/Q2Z.min()
    phi=np.sum(2*np.sqrt(S.u(c))/c*np.diff(x))
    assert abs(U[0]+6)<1e-3 and slack>0 and not any(count)
    assert g[-1]>0 and np.isfinite(g).all()
    assert float(mock['charge_floor'])<H-1 and area<float(mock['comparison_ceiling'])
    out=[('area_ratio',area),('charge_ratio',H-1),('Y_horizon',y),('q_horizon',S.qh),('reading_error',miss),
         ('stability_input_slack',slack),('certificate_min',g.min()),('certificate_end',g[-1]),
         ('negative_directions_32000',count[-1]),('scalar_range',phi),('coupling_variation',zratio),('U_min',U.min()),('U_max',U.max())]
    for k,v in out: print(f'{k:28s}{v:.8g}')
    with (here/'stable.csv').open('w',newline='') as fh:
        w=csv.writer(fh,lineterminator='\n'); w.writerow(['quantity','value'])
        w.writerows([k,f'{v:.6g}' if k!='reading_error' else '<1e-8'] for k,v in out)

if __name__=='__main__': main()
