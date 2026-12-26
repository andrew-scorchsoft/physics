#!/usr/bin/env python3
"""Integrate the unaveraged homogeneous polar action through turn-on of its angle.

x=chi/M, N=ln(a), psi=x_inf-x, W=U/(M²H0²). Friedmann and both KG
equations are evolved without reference E or an angular number fluid.
"""
import json
from math import gamma
import csv
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicHermiteSpline
from early_domain import OB, OC, OP, OR, OM, OL, B, X0, MASS, X_INF, S0, A, state

OUT = Path(__file__).resolve().parent
AMPLITUDE = (MASS*X0)**2
J_TARGET = 3*OP/MASS
AI, AF = 3e-10, 1.3e-6

def potential(n_points, a_hi=1e-4):
    n=np.linspace(np.log(1e-13),np.log(a_hi),n_points)
    def rhs(loga,s):
        a=np.exp(loga)
        return -np.sqrt(3*OC*a)/(2*B*np.sqrt(OR+OM*a+OL*a**4)*np.sqrt(1+s*s))
    sol=solve_ivp(rhs,(0,n[0]),[S0],rtol=1e-13,atol=5e-16,method='DOP853',dense_output=True)
    a=np.exp(n);s=sol.sol(n)[0]
    if a_hi>1:
        future=solve_ivp(rhs,(0,n[-1]),[S0],rtol=1e-13,atol=5e-16,method='DOP853',dense_output=True)
        s[n>0]=future.sol(n[n>0])[0]
    e=np.sqrt(OR/a**4+OM/a**3+OL)
    x=B*(1+s*s); psi=X_INF-x; p=-np.sqrt(3*OC/a**3)*s/np.sqrt(1+s*s)
    u=3*OL+p*p/2;ux=(3*OC/(1+s*s)/a**3/x-3*e*p)/2
    spline=CubicHermiteSpline(np.log(psi),np.log(u),-psi*ux/u,extrapolate=False)
    derivative=spline.derivative()
    def evaluate(psi):
        l=np.log(psi)
        u=np.exp(spline(l))
        return u,-u*derivative(l)/psi
    return evaluate

def run(theta_i, n_points, rtol, ai, af):
    pref=potential(n_points)
    def terms(n,y):
        psi,psi_n,theta,theta_n=y
        x=X_INF-psi; a=np.exp(n)
        u,ux=pref(psi)
        denom=3-(psi_n*psi_n+x*x*theta_n*theta_n)/2
        e2=(3*OB/a**3+3*OR/a**4+u+2*AMPLITUDE*np.sin(theta/2)**2)/denom
        ep=-( (3*OB/a**3+4*OR/a**4)/e2 + psi_n**2+x*x*theta_n**2)/2
        return x,e2,ep,ux
    def rhs(n,y):
        psi,psi_n,theta,theta_n=y
        x,e2,ep,ux=terms(n,y)
        return [psi_n, -(3+ep)*psi_n+ux/e2-x*theta_n**2, theta_n,
                -(3+ep-2*psi_n/x)*theta_n-AMPLITUDE/(x*x*e2)*np.sin(theta)]
    # Set the asymptotic radiation tracker and frozen regular angular mode.
    psi=A*np.sqrt(ai)
    hi_rad=np.sqrt(OR)/ai**2; mi=MASS*X0/(X_INF-psi)
    initial=[psi,psi/2,theta_i*(1-(mi/hi_rad)**2/20),-(mi/hi_rad)**2*theta_i/5]
    def node(n,y):return y[2]
    node.direction=1
    result=solve_ivp(rhs,(np.log(ai),np.log(af)),initial,rtol=rtol,
             atol=np.array([1e-15,1e-15,1e-17,1e-16]),method='DOP853',events=node,max_step=.075,dense_output=True)
    if not result.success:raise RuntimeError(result.message)
    nodes=result.t_events[0]
    if len(nodes)<12:raise ValueError('need late oscillations')
    def phase_action(n,y):
        psi,psi_n,theta,theta_n=y; x,e2,_,_=terms(n,y)
        # WKB action in q=a^(3/2)x theta; +dot(m)/(2m) removes leading secular variation.
        m=MASS*X0/x
        boost=1.5-psi_n/(2*x)
        return np.exp(3*n)*x*x/(2*m)*(e2*(theta_n+boost*theta)**2+m*m*theta**2)
    def sampled(n):
        y=result.sol(n);x,e2,_,_=terms(n,y); a=np.exp(n)
        design=state(a);theta=y[2];theta_n=y[3]
        rho_theta=x*x*e2*theta_n**2/2+2*AMPLITUDE*np.sin(theta/2)**2
        rho_av=3*OP/a**3*X0/design['x']
        return dict(z=1/a-1,mH=MASS*X0/x/np.sqrt(e2),theta=theta,phase_omega=rho_theta/(3*e2),
                  E_minus_ref=np.sqrt(e2)/design['E']-1,
                  displacement_minus_ref=y[0]/(X_INF-design['x'])-1,
                  xN_minus_ref=-y[1]/design['xN']-1,phase_density_minus_av=rho_theta/rho_av-1,
                  action_minus_target=phase_action(n,y)/J_TARGET-1)
    # Average in ln(a) across an integer number of complete oscillations. Recover
    # the target number to O((H/m)^2); average check uses end-point and window choices.
    def averaged(j):
        n=np.linspace(nodes[-j],nodes[-1],32*(j-1)+1)
        y=result.sol(n)
        return np.trapezoid(phase_action(n,y),n)/(n[-1]-n[0])/J_TARGET
    lo,hi=nodes[-9],nodes[-1]
    tail=[sampled(n) for n in np.linspace(lo,hi,201)]
    def matching(j):
        rows=[sampled(n) for n in np.linspace(nodes[-j],nodes[-1],32*(j-1)+1)]
        w=np.ones(len(rows));w[[0,-1]]=.5
        return dict(a=np.exp((nodes[-j]+nodes[-1])/2),
                    relative_displacement=np.average([v['displacement_minus_ref'] for v in rows],weights=w),
                    relative_velocity=np.average([v['xN_minus_ref'] for v in rows],weights=w))
    trans=[sampled(np.log(1/(1+z))) for z in [1e9,1e8,2.66564e7,1.53899e7,8.43e6,2.6651e6,1e6] if ai<=1/(1+z)<=af]
    return (dict(theta_i=theta_i,a_i=ai,a_f=af,potential_nodes=n_points,relative_tolerance=rtol,
           post_onset_matches={str(j-1):matching(j) for j in [5,9]},
           positive_crossings=len(nodes),ending_mH=sampled(np.log(af))['mH'],
           action_over_target=averaged(9),change_if_four_instead_of_eight_cycles=averaged(5)-averaged(9),
           tail_z_range=[tail[-1]['z'],tail[0]['z']],
           tail_minmax={k:[min(t[k] for t in tail),max(t[k] for t in tail)]
                  for k in ['E_minus_ref','displacement_minus_ref','xN_minus_ref',
                            'phase_density_minus_av','action_minus_target']}),trans)

def main():
    seed=1.5e-4
    base,_=run(seed,1401,5e-10,AI,AF)
    angle=seed/np.sqrt(base['action_over_target'])
    trial,_=run(angle,1401,5e-10,AI,AF)
    angle/=np.sqrt(trial['action_over_target'])
    final,table=run(angle,1401,5e-10,AI,AF)
    check,_=run(angle,2801,5e-11,AI/3,AF)
    low_temperature,_=run(angle,2801,5e-11,1e-8,AF)
    c_rad=2**.75*gamma(1.25)/np.sqrt(np.pi)
    theta_rad=np.sqrt(J_TARGET*np.sqrt(MASS*X0/X_INF)/(np.sqrt(2)*X_INF**2*c_rad**2*OR**.75))
    with (OUT/'polar-onset-history.csv').open('w') as f:
        wr=csv.DictWriter(f,fieldnames=table[0],lineterminator='\n');wr.writeheader();wr.writerows(table)
    out=dict(baseline=final,earlier_start_refined_grid_and_tolerance=check,
             post_annihilation_start_a_1em8=low_temperature,
             first_principles_constant_mass_radiation_Bessel_angle_rad=theta_rad,
             target_comoving_action_M2H0=J_TARGET,normalisation_protocol='initial angle shot on final eight complete oscillations')
    assert abs(final['action_over_target']-1)<2e-7
    assert abs(check['action_over_target']-final['action_over_target'])<3e-6
    (OUT/'polar-onset-results.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps(out,indent=2))

if __name__=='__main__': main()
