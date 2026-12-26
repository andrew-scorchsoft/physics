"""Charge-product interpretation and independent orbital-pressure resonance benchmarks."""
from pathlib import Path
import csv
import json

import numpy as np
from scipy.integrate import quad
from scipy.special import jv

G = 6.67430e-11                   # SI
GEV_C2_KG = 1.7826619216278976e-27
HBAR_EV_S = 6.582119569509067e-16
DAY = 86400.
RHO_GEV_CM3 = .3
RHO = RHO_GEV_CM3 * GEV_C2_KG * 1e6
ROOT = Path(__file__).resolve().parent


def orbit(period_days, eccentricity, harmonic=1):
    period = period_days * DAY
    shape = abs(jv(harmonic,harmonic*eccentricity))/harmonic
    pmax = 6*G*RHO*period**2*shape
    # Purely central perturbation conserves a(1-e^2) as orbital angular momentum is fixed.
    emax = pmax/period * (1-eccentricity**2)/(3*eccentricity)
    return np.pi*HBAR_EV_S*harmonic/period,pmax,emax


def work_integral_shape(e,n):
    # Average of r dot(r) times the forcing over an unperturbed Kepler ellipse.
    def integrand(E):
        M=E-e*np.sin(E)
        return e*np.sin(n*M)*np.sin(E)*(1-e*np.cos(E))
    return quad(integrand,0,2*np.pi,epsabs=1e-16)[0]/(2*np.pi)


def main():
    beta=-1/64; alpha=2*beta**2; limit=.004
    qs=dict(radius=64,phase_charge=beta,phase_pair_force=alpha,eta_DM_95=limit,
            portal_charge_difference_limit=limit/(2*abs(beta)),
            max_admixture_signal=alpha,admixture_fraction_limit=limit/alpha,
            phase_pair_equivalent_detectability_radius=np.sqrt(2/limit),
            sources_all_phase=True,minimal_neutral_eotvos_value=0.)
    fac=2*beta
    qlab=-4e-5/fac
    qerr=7e-5/abs(fac)
    qs['Be_minus_Ti_charge_central']=qlab
    qs['Be_minus_Ti_charge_1sigma']=qerr
    qs['Be_minus_Ti_approx_gaussian_95_interval']=[qlab-1.96*qerr,qlab+1.96*qerr]
    # Zhu et al. 2019 Table 1, and Freire et al. 2011 as quoted in Blas et al. 2020 Sec. VIA.
    data=[('J1713+0747',67.8251299228,np.hypot(-.0000747752,.0000049721),.15e-12,4e-18),
          ('J1903+0327',95.174117277,.4366784,33e-12,6e-17)]
    rows=[]
    for name,P,e,dp,de in data:
        for n in range(1,5):
            m,pmax,emax=orbit(P,e,n)
            num=work_integral_shape(e,n)
            ana=jv(n,n*e)/n
            assert np.isclose(num,ana,rtol=1e-7,atol=3e-16)
            rows.append([name,P,e,n,m,pmax,dp,dp/pmax,emax,de,de/emax])
    with (ROOT/'binary-resonances.csv').open('w') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(['binary','Pb_days','e','harmonic','m_theta_on_resonance_eV','max_abs_Pbdot','published_Pbdot_error',
                    'Pbdot_error_over_signal','max_abs_edot_per_s','edot_component_or_scalar_error_per_s','e_error_scale_over_signal'])
        w.writerows(rows)
    # Waveform validations across eccentricities where the first four coefficients are appreciable.
    qs['max_Bessel_vs_Kepler_absolute_error']=max(abs(work_integral_shape(e,n)-jv(n,n*e)/n)
                                                    for e in [.03,.3,.6,.8] for n in range(1,5))
    qs['coefficient_GSI_at_100d']=6*G*RHO*(100*DAY)**2
    qs['density_GeV_cm3']=RHO_GEV_CM3
    (ROOT/'charge-and-checks.json').write_text(json.dumps(qs,indent=2)+'\n')

if __name__=='__main__':main()
