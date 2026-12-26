#!/usr/bin/env python3
"""Uncorrelated CDM entropy template illustration from the shot polar misalignment."""
import json
import numpy as np
from early_domain import OUT,X_INF
from polar_onset import run,AI,AF

def main():
    data=json.loads((OUT/'polar-onset-results.json').read_text())
    theta=data['baseline']['theta_i']
    estimates=[]
    for step in [.01,.0025]:
        hi,_=run(theta*np.exp(step),1401,1e-10,AI,AF)
        lo,_=run(theta*np.exp(-step),1401,1e-10,AI,AF)
        slope=np.log(hi['action_over_target']/lo['action_over_target'])/(2*step)
        estimates.append(dict(logtheta_step=step,action_plus=hi['action_over_target'],
                     action_minus=lo['action_over_target'],dlog_action_dlog_angle=slope))
    beta=.038; ars=2.1e-9;mplanck=2.435e18
    deriv=estimates[-1]['dlog_action_dlog_angle']
    bound=2*np.pi*X_INF*theta/deriv*np.sqrt(beta/(1-beta)*ars)
    tensor=2*bound**2/(np.pi**2*ars)
    out=dict(theta_i_rad=theta,dlogN_dlogtheta=deriv,difference_checks=estimates,
        external_CDI_template_beta95=beta,pivot_wavenumber_Mpc=.05,
        scalar_curvature_power=ars,Hinf_over_Mpl=bound,Hinf_GeV=bound*mplanck,
        r_upper_tensor_to_curvature=tensor,chi_inflation_assumed_over_Mpl=X_INF,
        angle_fluctuation_rms_per_logk_over_theta=bound/(2*np.pi*X_INF*theta),
        fractional_CDI_number_perturbation_per_logk=np.sqrt(beta/(1-beta)*ars))
    assert abs(deriv-2)<.002 and abs(deriv-estimates[0]['dlog_action_dlog_angle'])<2e-5
    (OUT/'isocurvature.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps(out,indent=2))
if __name__=='__main__':main()
