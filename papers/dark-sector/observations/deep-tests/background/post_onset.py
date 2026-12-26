#!/usr/bin/env python3
"""Matched WKB follow-up of two independent full-polar cycle windows to today."""
import csv
import json
import numpy as np
from scipy.integrate import solve_ivp
from early_domain import OR, OB, OP, X0, X_INF, OUT, state
from polar_onset import potential

def integrate(match,nodes,use_control):
    a0=match['a']; reference=state(a0)
    w=potential(nodes,a_hi=1.02)
    psi=X_INF-reference['x']; vel=-reference['xN']
    if not use_control:
        psi*=1+match['relative_displacement']
        vel*=1+match['relative_velocity']
    def quantities(n,psi,vel):
        a=np.exp(n);x=X_INF-psi;u,ux=w(psi)
        rho=3*OP/a**3*X0/x
        e2=(3*OB/a**3+3*OR/a**4+rho+u)/(3-vel**2/2)
        hprime=-.5*((3*OB/a**3+4*OR/a**4+rho)/e2+vel**2)
        return e2,ux,rho,x,hprime
    def rhs(n,y):
        psi,vel=y
        e2,ux,rho,x,hprime=quantities(n,psi,vel)
        return [vel,-(3+hprime)*vel+(ux-rho/x)/e2]
    sol=solve_ivp(rhs,(np.log(a0),0),[psi,vel],method='DOP853',rtol=3e-12,
                  atol=[1e-14,1e-15],dense_output=True)
    if not sol.success:raise RuntimeError(sol.message)
    rows=[]
    for z in [3e5,1e5,1e4,3400,1089,100,3,0]:
        a=1/(1+z);n=np.log(a);psi,vel=sol.sol(n);e2,_,_,x,_=quantities(n,psi,vel)
        ref=state(a);rows.append(dict(z=z,H_minus_design=np.sqrt(e2)/ref['E']-1,
                   x_minus_design=x-ref['x'],xN_minus_design=-vel/ref['xN']-1))
    return rows

def main():
    info=json.loads((OUT/'polar-onset-results.json').read_text())
    rows=[]
    for label in ['baseline','earlier_start_refined_grid_and_tolerance']:
        for w,match in info[label]['post_onset_matches'].items():
            for control in [False,True]:
                grid=8001 if label=='baseline' else 16001
                data=integrate(match,grid,control)
                for d in data:rows.append(dict(onset_run=label,window_cycles=w,
                                      exact_control=control,**d))
    with (OUT/'post-onset-history.csv').open('w') as f:
        wr=csv.DictWriter(f,fieldnames=rows[0],lineterminator='\n');wr.writeheader();wr.writerows(rows)
    print([r for r in rows if r['onset_run']=='baseline' and r['window_cycles']=='8' and not r['exact_control']])

if __name__=='__main__':main()
