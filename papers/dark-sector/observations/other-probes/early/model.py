#!/usr/bin/env python3
"""Weakly coupled inverse-radius phase; all quantities in reduced M and H0 units."""
from pathlib import Path
import csv
import json
import numpy as np
from scipy.integrate import solve_ivp, quad
from scipy.interpolate import CubicHermiteSpline
from scipy.optimize import brentq

HERE=Path(__file__).resolve().parent
O_B, O_P, F0, O_R, X0 = .049, .265, .999, .000092, 64.
O_C=O_P/F0
O_L=1-O_B-O_C-O_R
B_RAD=F0*X0  # b in designer equation, unrelated to angle potential amplitude B
C_OVER_H=299792.458/67.4  # Mpc
START,FINISH=-np.log(4.),np.log(1.10)  # science interval 0<=z<=3, finite future extension
S0=np.sqrt((1-F0)/F0)


def totals(n):
    inv=np.exp(-n)
    e2=(O_B+O_C)*inv**3+O_R*inv**4+O_L
    hdot=-1.5*(O_B+O_C)*inv**3-2*O_R*inv**4
    return np.sqrt(e2),hdot,3*O_C*inv**3


def s_rhs(n,s):
    h,_,cref=totals(n)
    return -np.sqrt(cref)/(2*B_RAD*h*np.sqrt(1+s*s))


def ivp(f,t,y,**kw):
    res=solve_ivp(f,t,y,rtol=3e-12,atol=2e-14,method='DOP853',dense_output=True,**kw)
    if not res.success:raise ArithmeticError(res.message)
    return res.sol


def trajectory(na,nb):
    # Solve either side of today, preserving the original defining boundary data.
    past=ivp(s_rhs,(0,na),[S0]); future=ivp(s_rhs,(0,nb),[S0])
    def evaluate(n):
        n=np.asarray(n)
        return np.where(n<=0,past(np.minimum(n,0))[0],future(np.maximum(n,0))[0])
    return evaluate


def values(n,s):
    h,hdot,cref=totals(n)
    x=B_RAD*(1+s*s)
    phase=cref/(1+s*s)
    p=-np.sqrt(cref)*s/np.sqrt(1+s*s)
    acc=(phase/x-3*h*p)/2
    u=3*O_L+p*p/2
    uxx=(phase/x*(-3*h-2*p/x)-3*hdot*p-3*h*acc)/(2*p)
    mr2=uxx+2*phase/x**2
    mass=X0/x
    d=-p/(h*x)
    return dict(x=x,p=p,h=h,phase=phase,U=u,Ux=acc,Uxx=uxx,mr2=mr2,mass=mass,
                d=d,alpha=2/x**2,fr=1/(1+s**2),qmax=np.sqrt(phase)/(h*x),
                w=(p*p/2-u)/(p*p/2+u),horizon_mass=np.sqrt(mr2)/h,lam=C_OVER_H/np.sqrt(mr2))


def check_and_evolve(s_at,n0,n1):
    # Tabulate U(x), U'(x) on a larger interval; independent evolution only uses
    # the interpolated potential, matter equations, and the dynamical H, never H_ref.
    n_train=np.linspace(START-.04,FINISH+.03,3001)
    vv=values(n_train,s_at(n_train))
    potential=CubicHermiteSpline(vv['x'][::-1],vv['U'][::-1],vv['Ux'][::-1],extrapolate=False)
    def force_rhs(n,y):
        x,v,h=y
        rho=3*O_P*np.exp(-3*n)*X0/x
        dh=(-3*O_B*np.exp(-3*n)-4*O_R*np.exp(-4*n)-rho-v*v)/(2*h)
        return [v/h,-3*v+(rho/x-potential(x,1))/h,dh]
    initial=values(n0,s_at(n0))
    solution=ivp(force_rhs,(n0,n1),[initial['x'],initial['p'],initial['h']],max_step=.012)
    ng=np.linspace(n0,n1,501)
    x,v,h=solution(ng)
    expected=values(ng,s_at(ng))
    rho=3*O_P*np.exp(-3*ng)*X0/x
    closure=(3*O_B*np.exp(-3*ng)+3*O_R*np.exp(-4*ng)+rho+v*v/2+potential(x))/(3*h*h)-1
    return dict(max_rel_expansion_error=float(max(abs(h/expected['h']-1))),
                max_abs_field_over_M_error=float(max(abs(x-expected['x']))),
                max_abs_Friedmann_residual=float(max(abs(closure))))


def subhorizon_growth(s_at,is_reference):
    # Pressureless, subhorizon, unscreened limit k/a >> H,m_r and below phase's wave-pressure cutoff.
    # Illustrative common seeds, not CMB-matched amplitudes; radiation smooth at z<=3.
    def rhs(n,y):
        db,vb,dc,vc=y
        s=s_at(n); v=values(n,s); h,hd,cref=totals(n)
        op=cref/(3*h*h) if is_reference else v['phase']/(3*h*h)
        ob=O_B*np.exp(-3*n)/(h*h)
        g=1.5*(ob*db+op*dc)
        drift=0 if is_reference else v['d']
        alpha=0 if is_reference else v['alpha']
        return [vb,-(2+hd/h**2)*vb+g,vc,-(2+hd/h**2+drift)*vc+g+1.5*op*alpha*dc]
    initial_growth=((O_B+O_C)*np.exp(-3*START)/totals(START)[0]**2)**.55
    return ivp(rhs,(START,0),[1.,initial_growth,1.,initial_growth])


def main():
    s_at=trajectory(START-.05,FINISH+.04)
    grid=np.unique(np.r_[np.linspace(START,FINISH,2001),0.]); v=values(grid,s_at(grid))
    assert np.min(v['mr2'])>0 and np.min(s_at(grid))>0
    assert v['alpha'].max()<.0017
    near=check_and_evolve(s_at,START,FINISH)
    # Independent scalar implicit solution to the regularised square-root ODE.
    def primitive(s):
        return np.arcsinh(s)+s*np.sqrt(1+s*s)
    def inverse(n):
        distance=quad(lambda x:np.sqrt(totals(x)[2])/totals(x)[0],0,n,epsabs=1e-12)[0]
        target=primitive(S0)-distance/B_RAD
        return brentq(lambda s:primitive(s)-target,0,1.,xtol=1e-14)
    err=max(abs(s_at(x)-inverse(x)) for x in np.linspace(START,FINISH,31))
    assert err<2e-11 and max(near.values())<3e-8
    exact=subhorizon_growth(s_at,False); ref=subhorizon_growth(s_at,True)
    rows=[]
    for z in [0,.05,.5,1.,2.,3.]:
        n=-np.log1p(z); q=values(n,s_at(n))
        db,vb,dc,vc=exact(n); dr,vr,_,_=ref(n)
        matter=(O_B*db+O_C*q['fr']*dc)/((O_B+O_C)*dr)
        rows.append([z,q['x'],q['fr'],q['mass'],q['d'],q['alpha'],q['w'],q['Uxx'],
                     q['mr2'],q['lam'],q['qmax'],dc/db-1,matter-1])
    with (HERE/'survivor-history.csv').open('w') as f:
        out=csv.writer(f,lineterminator='\n')
        out.writerow(['z','chi_over_M','phase_fraction_of_reference_dust','mass_over_today','dlnm_dN',
                      'pair_force_alpha','radial_w','U_xx_over_H02','effective_mass_sq_over_H02',
                      'physical_range_Mpc','max_scalar_growth_rate_over_H','phase_to_baryon_bias_minus1',
                      'Weyl_density_amplitude_vs_reference_minus1_common_seeds'])
        out.writerows(rows)
    # Full warp redshift range is a subset of this interval; shortest range for z<=3 reported.
    mask=grid<=0
    summary=dict(Omega_b0=O_B,Omega_phase0=O_P,Omega_reference_c0=O_C,Omega_r0=O_R,Omega_lambda_ref=O_L,
                 chi0_M=X0,b_M=B_RAD,reference_H0_kmsMpc=67.4,alpha0=float(2/X0**2),
                 alpha_envelope=.0017,force_fraction_of_envelope=float((2/X0**2)/.0017),
                 implicit_solution_max_s_error=float(err),independent_KG_Raychaudhuri=near,
                 science_interval_z=[0,3],future_check_a=1.1,
                 max_force_scalar_growth_over_H=float(max(v['qmax'][mask])),
                 range_span_Mpc=[float(min(v['lam'][mask])),float(max(v['lam'][mask]))],
                 mass_change_z3_to_z0=float(1/rows[-1][3]-1),
                 field_excursion_z3_to_z0_M=float(rows[-1][1]-X0),
                 effective_mass_over_H_minmax=[float(min(v['horizon_mass'][mask])),float(max(v['horizon_mass'][mask]))])
    (HERE/'survivor-checks.json').write_text(json.dumps(summary,indent=2)+'\n')
    print(json.dumps(summary,indent=2))


if __name__=='__main__':main()
