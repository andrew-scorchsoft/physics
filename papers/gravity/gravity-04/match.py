"""Nonlinear numerical check of current and susceptibility matching.

Keep v fixed and vary J=log(q/q_ref). Use the tail solution of gap.py plus
four independent, smooth compact functions. Match the current cost offset,
d mu/dQ at fixed horizon, and both parts of a complex admittance. Include a
second, withheld frequency. All frequencies are in horizon units.

This is a diagnostic, not a validated solver or part of the existence proof.
The finite frequency response uses the physical flux after division by the
static solution. With a=Z(C/C0)^2 and (a w_z)_z+omega^2 a w=0, the variable
Y=a w_z/w obeys Y_b=-(omega^2 a+Y^2/a)/v, Y_h=i omega a_h. At the boundary
Y and the canonical logarithmic derivative differ by a common real term.
The far solution agrees exactly for both exteriors. For speed, propagate
that common admittance to the join only once per resolution.

The static charge calculation avoids third derivatives of J. Set
h=gamma b^2 S/(4Q), y=T^{-1}h_b, D=vS. The shifted flux
t=D y_b+(P-P_h)y+h-h_h has t_b=(P-P_h)y_b. Solve with zero y_b at zero,
t=0 at the horizon. Integrate h_b y by parts. See thermodynamics.py.
"""
from pathlib import Path
import csv
import numpy as np
from scipy.integrate import solve_ivp,solve_bvp,simpson,cumulative_simpson
from scipy.interpolate import make_interp_spline,CubicSpline
from gap import base,tail,GAMMA,C0,Q
from scipy.special import expit
from gap_static import bump
BA,BB=.10,.98
from pair import A

FIT=5.
HOLD=2.
MAG=-2.e-7


def ref(x):
    q0,_,C,_,_,_,_=base(x)
    return 4/(q0*(4-3*x*x))*(C/C0)**2


def transport(freq, start, end, initial, coupling, spacing):
    def flow(b,state):
        a=coupling(b)
        return -(freq**2*a+state**2/a)/base(b)[3]
    sol=solve_ivp(flow,[start,end],[initial],method='DOP853',max_step=spacing,
                  rtol=1e-12,atol=1e-13)
    assert sol.success
    return sol.y[0,-1]


def sample(x,J):
    q0,f0,C0b,v,vp,_,_=base(x)
    safe=np.where(x>BA,x,1.)
    j,g,g2=[np.where(x>BA,J(x,nu=i),0.) for i in range(3)]
    q=q0*np.exp(j)
    C=C0b+v*g/safe**2
    Cp=-4+3*x*x+((vp-2*v/safe)*g+v*g2)/safe**2
    S=4*A*q0+4*g/safe
    Z=-4/(q*Cp)
    P=.5*x*x*S*C-2*x*Cp+2*C
    h=GAMMA*x*x*S/(4*Q)
    return v, f0*np.exp(-j), C, Z, S, P, h


def thermo(x,J):
    v,f,C,Z,S,P,h=sample(x,J)
    interp=CubicSpline(x,np.stack([v*S,P-P[-1],h-h[-1]]),axis=1)
    def rhs(b,state):
        D,W,H=interp(b)
        grad=(state[1]-W*state[0]-H)/D
        return np.array([grad,W*grad])
    def bc(left,right):
        return [left[1]-(P[0]-P[-1])*left[0]+h[-1],right[1]]
    mesh=np.linspace(0,1.-1e-7,301)
    y=np.zeros((2,len(mesh)))
    sol=solve_bvp(rhs,bc,mesh,y,tol=5e-10,max_nodes=9000)
    assert sol.success,sol.message
    value=sol.sol(x)[0]
    integral=h[-1]*value[-1]-simpson(h*sol.sol(x,nu=1)[0],x=x)
    return .75-(P[0]-P[-1]+GAMMA*S[-1])/(4*Q**2)-integral


def experiment(n,coeff=None):
    x=np.linspace(0,1,n+1)
    sub=(x>=BA)&(x<=BB)
    inside=(x>BA)&(x<BB)
    w=np.zeros_like(x)
    t=(x[inside]-BA)/(BB-BA)
    w[inside]=expit(1/(1-t)-1/t)
    w[x>=BB]=1.
    y=np.zeros_like(x)
    y[x>BA]=tail(MAG,BA)(x[x>BA])[0]
    modes=np.stack([bump(x,c)[0] for c in [.31,.45,.62,.775]],axis=1)
    spacing=5/n
    shared={om:transport(om,1.-1.e-9,BB,1j*om*ref(1.),ref,spacing) for om in (FIT,HOLD)}

    def observe(shift,amps):
        y1=shift*w*y+MAG*modes@amps
        J=make_interp_spline(x,np.log1p(y1),k=5)
        v,f,C,Z,S,P,h=sample(x,J)
        a=Z*(C/C0)**2
        interpolator=CubicSpline(x,a)
        jump=simpson(4*C0/(Z[sub]*C[sub]**2*v[sub]),x=x[sub])
        muQ=thermo(x,J)
        def read(om):
            m=transport(om,BB,0.,shared[om],interpolator,spacing)
            return m.real,m.imag
        estimates=np.array([jump,muQ,*read(FIT),*read(HOLD)])
        M=np.gradient(x*v*S-P,x,edge_order=2)-x**2*v*S
        return estimates,J,np.array([S.min(),Z.min(),M.min()])

    zero=np.zeros(4)
    baseline=observe(0,zero)[0]
    def residual(u):
        return ((observe(1,u)[0]-baseline)/MAG)[:4]
    if coeff is None:
        eye=np.eye(4)
        jac=np.column_stack([(residual(.05*c)-residual(-.05*c))/.1 for c in eye])
        print('Jacobian',jac,'condition',np.linalg.cond(jac))
        coeff=zero
        for i in range(7):
            residuals=residual(coeff)
            print('iteration',i,'scaled residual',residuals,'coefficients',coeff)
            if max(abs(residuals))<1e-5:break
            coeff=coeff-np.linalg.solve(jac,residuals)
    obs,J,mins=observe(1,coeff)
    diff=obs-baseline
    print('n, differences, minima',n,diff,mins)
    v,f,C,Z,S,P,h=sample(x,J)
    rate=4*C0/(Z*C**2)
    rate0=4/(C0*ref(x))
    i=int(BB*n)
    curve=cumulative_simpson((rate[:i+1]-rate0[:i+1])/v[:i+1],x=x[:i+1],initial=0.)
    peak=np.max(abs(curve))
    tail_err=np.max(abs(rate[i:]-rate0[i:]))
    print('peak dp, tail rate error',peak,tail_err)
    return coeff,[n,MAG,*coeff,*diff,peak,tail_err,*mins]


def main():
    c,r=experiment(2000)
    _,s=experiment(4000,c)
    for row in [r,s]:
        assert max(abs(np.array(row[6:10])))<1.e-8
        assert np.linalg.norm(row[10:12])>1.e-7
        assert row[12]>1.e-6 and row[13]<1.e-8 and min(row[14:])>0
    with Path(__file__).with_suffix('.csv').open('w',newline='') as dst:
        w=csv.writer(dst,lineterminator='\n')
        w.writerow('cells shift c0 c1 c2 c3 dp_end dmuQ dRe_fit dIm_fit dRe_hold dIm_hold peak_dp tail_rate minS minZ minM'.split())
        w.writerows([[f'{x:.12g}' for x in row] for row in (r,s)])


if __name__=='__main__':
    main()
