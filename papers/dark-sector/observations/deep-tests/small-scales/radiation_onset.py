"""Unaveraged radiation-era scalar control through misalignment oscillation onset."""
import csv
import json
import numpy as np
from scipy.integrate import solve_ivp, trapezoid
from scipy.interpolate import PchipInterpolator
from scipy.optimize import brentq
from scipy.special import jv, gamma, spherical_jn, sici
from wave_growth import HERE, MREF, HC, C_OVER_H, hu, trajectory, values
from model import O_R, O_B, O_C

TSTART=1e-6
WINDOW_HALF=4*np.pi
NORMAL=2**.25*gamma(1.25)

def background(t):
    norm=NORMAL*t**(-.25)
    return norm*jv(.25,t),-norm*jv(1.25,t)

def rad(t,q):
    y=q*np.sqrt(2*t/3)
    pot=np.ones_like(y)
    np.divide(3*spherical_jn(1,y),y,out=pot,where=y!=0)
    return pot,-3*spherical_jn(2,y)/(2*t)

def cdm(t,q):
    y=q*np.sqrt(2*t/3)
    pot,_=rad(t,q)
    # Euler+continuity analytic CDM response on a perfect radiation background.
    safe=np.maximum(y,1e-4)
    integral=np.euler_gamma+np.log(safe)-sici(safe)[1]+np.sinc(safe/np.pi)-1
    integral=np.where(y<1e-4,y*y/12-y**4/480,integral)
    return -1.5+3*(pot-1)-9*integral

def solve(q,centres,rtol=2e-10):
    q=np.asarray(q)
    def rhs(t,u):
        d,v=u.reshape(2,-1)
        phi,phit=background(t)
        pot,pott=rad(t,q)
        return np.r_[v,-1.5/t*v-(1+q*q/(2*t))*d+4*phit*pott-2*phi*pot]
    # Regular adiabatic solution without intrinsic misalignment isocurvature.
    # At q=0 the exact growing solution is delta_phi=t*phi_t*Phi_prim.
    start=np.r_[np.full(q.shape,-.4*TSTART**2),np.full(q.shape,-.8*TSTART)]
    ts=np.unique(np.concatenate([np.linspace(ct-WINDOW_HALF,ct+WINDOW_HALF,121) for ct in centres]))
    sol=solve_ivp(rhs,(TSTART,ts[-1]),start,t_eval=ts,method='DOP853',rtol=rtol,atol=rtol*.002)
    if not sol.success:raise RuntimeError(sol.message)
    d,v=sol.y.reshape(2,len(q),len(ts));phi,phit=background(ts)
    pot,_=rad(ts[None,:],q[:,None]); r=2*(phit*v-phit*phit*pot+phi*d);rho=phit*phit+phi*phi
    cold=cdm(ts[None,:],q[:,None])
    chk=0
    if q[0]==0:
        chk=float(np.max(abs(d[0]-ts*phit)/np.maximum(1,abs(ts*phit))))
    out={}
    for ct in centres:
        ik=abs(ts-ct)<=WINDOW_HALF+1e-10
        # Time average of physical density perturbation over the same window;
        # matter and scalar should share the same background density in the cold limit.
        a3=(2*ts[ik])**1.5
        window=.5*(1+np.cos(np.pi*(ts[ik]-ct)/WINDOW_HALF))
        delta=trapezoid(r[:,ik]*window,ts[ik],axis=1)/trapezoid(rho[ik]*window,ts[ik])
        delta_c=trapezoid(cold[:,ik]*window/a3,ts[ik],axis=1)/trapezoid(window/a3,ts[ik])
        out[ct]=delta/delta_c
    return out,chk

def main():
    hr=np.sqrt(O_R)/C_OVER_H
    ext=trajectory(-np.log(1e10),.01)
    mass=lambda n:values(n,ext(n))['mass']
    # Freeze the weak designer mass at onset. Its slow drift is recorded separately.
    n_on=brentq(lambda n:(MREF/HC)*mass(n)*np.exp(2*n)/hr-1,-25,-12)
    m=MREF/HC*mass(n_on);k_on=np.sqrt(hr*m);a_on=np.exp(n_on)
    centres=[60,225,900]
    q=np.unique(np.r_[np.linspace(0,2,161),hu(MREF)/k_on])
    res,check=solve(q,centres)
    records=[];details=[]
    for ct,ratio in res.items():
        a=a_on*np.sqrt(2*ct);power=ratio**2
        ix=np.flatnonzero(power<=.5)[0]
        half=PchipInterpolator(q,power).solve(.5,extrapolate=False)[0]
        if not q[ix-1] <= half <= q[ix]:
            raise ArithmeticError('Half-power crossing not found on first lobe')
        details.append(dict(mt=ct,z=1/a-1,m_over_H=2*ct,first_half_k_Mpcinv=float(half*k_on),
          P_at_canonical_Hu_k=float(power[q==hu(MREF)/k_on][0]),longwave_P_ratio=float(power[0]),
          formal_reference_matter_to_rad=(O_B+O_C)*a/O_R,
          fractional_mass_change_since_onset=float(mass(np.log(a))/mass(n_on)-1)))
        records.extend([ct,1/a-1,float(qq),float(qq*k_on),float(rr),float(rr**2)] for qq,rr in zip(q,ratio))
    small=np.array([0,.5,hu(MREF)/k_on,.9,1.1,1.5])
    tight,_=solve(small,[225],1e-12)
    nom,_=solve(small,[225])
    tolerance=float(max(abs(tight[225]-nom[225])))
    report=dict(m0_eV=MREF,frozen_m_over_today=float(mass(n_on)),k_m_equals_H_Mpcinv=k_on,
       z_m_equals_H=1/a_on-1,exact_adiabatic_q_zero_field_max_scaled_error=check,
       tolerance_rerun_max_abs_amplitude_ratio=tolerance,epochs=details)
    assert check<2e-6 and tolerance<1e-6 and abs(details[-1]['longwave_P_ratio']-1)<.001
    with (HERE/'radiation-onset-transfer.csv').open('w') as f:
        w=csv.writer(f,lineterminator='\n');w.writerow('mt z q k_Mpcinv averaged_delta_phase_over_cdm power_ratio'.split());w.writerows(records)
    (HERE/'radiation-onset-checks.json').write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps(report,indent=2))

if __name__=='__main__':
    main()
