"""Lensed-galaxy target and canonical halo control. No coupled-model mass function."""
from pathlib import Path
import csv
import json
import numpy as np
from scipy.integrate import quad, cumulative_trapezoid
from scipy.interpolate import PchipInterpolator
from scipy.optimize import brentq

HERE=Path(__file__).resolve().parent
# Bouwens et al. 2022/2023, arXiv:2205.11526v2, Table 2, z~6,
# (M*, phi* in Mpc^-3, alpha, curvature delta).
LF={'fiducial_lens':(-20.87,.00057,-1.87,.05),'nonparametric_lens':(-20.98,.00045,-1.98,.36)}
# Central entries of Table 3, z~6, 0.5-mag bins: these bins are correlated.
CENTRES=np.arange(-18.75,-14.24,.5)
CENTRAL_PHI=np.array([.0025,.0040,.0063,.0097,.015,.023,.034,.050,.071,.097])

def lf(mag, pars):
    ms,phi,alpha,delta=pars
    x=10**(-.4*(mag-ms))
    correction=10**(-.4*delta*max(mag+16,0)**2)
    return .4*np.log(10)*phi*x**(alpha+1)*np.exp(-x)*correction

def volume(h,om,orr,z):
    e=lambda x:np.sqrt(om*(1+x)**3+orr*(1+x)**4+1-om-orr)
    dm=299792.458/(100*h)*quad(lambda x:1/e(x),0,z)[0]
    return dm,dm*dm/(h*e(z))

def halo_counts(m0,c,m_min,step=1):
    data=np.loadtxt(HERE/'reference-z5p9.csv',delimiter=',',skiprows=1)[::step]
    k,p=data.T
    # Dimensionless power on comoving Mpc scale, physical (not h-scaled) units.
    d2=k**3*p/(2*np.pi**2)
    sig2=cumulative_trapezoid(d2,np.log(k),initial=0)
    rho=2.77536627e11*.674**2*(.049+.265/.999)
    mass=4*np.pi/3*rho*(c/k)**3
    ok=(sig2>0) & (mass<1e17)
    mass,d2,sig2=mass[ok][::-1],d2[ok][::-1],sig2[ok][::-1]
    nu=1.686**2/sig2
    mf=rho/(6*mass)*np.sqrt(2*nu/np.pi)*np.exp(-nu/2)*d2/sig2
    # Menci et al. 2017, eq. (3), applied to ordinary CDM baseline once.
    mcut=1.6e10*(m0/1e-22)**(-4/3)
    mf*=(1+(mcut/mass)**1.1)**(-1.2)
    if not mass[0]<m_min:
        raise ValueError('Requested mass is below cached spectrum coverage')
    keep=mf>1e-100
    return float(PchipInterpolator(np.log(mass[keep]),mf[keep]).integrate(np.log(m_min),np.log(mass[keep][-1])))

def main():
    z=5.9
    dpub,vpub=volume(.7,.3,0,z); dmod,vmod=volume(.674,.049+.265/.999,.000092,z)
    vratio=vpub/vmod
    # Units check only: line-of-sight thin-shell flux and volume convention.
    # Cluster lens models and individual fluxes are not re-fit.
    rows=[]
    for threshold in [-17.,-15.,-14.3,-13.]:
        for name,pars in LF.items():
            n=quad(lambda m:lf(m,pars),-28,threshold,points=[-16.] if threshold>-16 else None)[0]
            rows.append([name,threshold,n,threshold-5*np.log10(dmod/dpub),n*vratio])
    with (HERE/'hff-target.csv').open('w') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(['table2_lens_choice','Muv_faint_published','n_published_Mpc3','Muv_faint_shell_converted','n_shell_converted_Mpc3'])
        w.writerows(rows)
    n_target=next(r[-1] for r in rows if r[0]=='fiducial_lens' and r[1]==-14.3)
    rows=[]
    for m in [1.5e-22,3e-22,1e-21,3e-21,1e-20,3e-20]:
        for c in [2.5,2.6,2.7]:
            for mmin in [1e6,1e7,1e8,1e9,1e10]:
                count=halo_counts(m,c,mmin)
                cdm=halo_counts(np.inf,c,mmin)
                rows.append([m,c,mmin,1.6e10*(m/1e-22)**(-4/3),count,n_target/count,cdm,count/cdm])
    with (HERE/'canonical-halo-counts.csv').open('w') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(['m0_eV','sharp_k_c','halo_min_Msun','canonical_M0_Msun','n_above_min_Mpc3','target_minus14p3_over_halos','n_cdm_Mpc3','canonical_to_cdm_halo_density'])
        w.writerows(rows)
    with (HERE/'canonical-host-threshold.csv').open('w') as f:
        w=csv.writer(f,lineterminator='\n'); w.writerow(['m0_eV','sharp_k_c','lens_assumption','target_Mpc3','host_min_equality_Msun'])
        for m in [1.5e-22,3e-22,1e-21,3e-21,1e-20,3e-20]:
            for c in [2.5,2.6,2.7]:
                for lens,pars in LF.items():
                    target=quad(lambda mag:lf(mag,pars),-28,-14.3,points=[-16])[0]*vratio
                    fun=lambda x:halo_counts(m,c,np.exp(x))-target
                    if fun(np.log(1e6))>0:
                        threshold=np.exp(brentq(fun,np.log(1e6),np.log(1e12)))
                        w.writerow([m,c,lens,target,threshold])
    checks={'z':z,'hff_published_to_branch_shell_volume_density_factor':vratio,
            'hff_published_to_branch_shell_Muv_shift':float(-5*np.log10(dmod/dpub)),
            'table3_finite_window_minus19_to_minus14_Mpc3':float(.5*sum(CENTRAL_PHI)),
            'table2_fiducial_same_window_Mpc3':quad(lambda m:lf(m,LF['fiducial_lens']),-19,-14,points=[-16])[0],
            'camb_table_downsample_2x_relative_change':halo_counts(1e-20,2.6,1e8,2)/halo_counts(1e-20,2.6,1e8)-1}
    assert abs(checks['camb_table_downsample_2x_relative_change'])<.0001
    (HERE/'abundance-checks.json').write_text(json.dumps(checks,indent=2)+'\n')
    print(json.dumps(checks,indent=2))
    print('canonical 1e-20 eV, c=2.6');print(*[r for r in rows if r[0]==1e-20 and r[1]==2.6],sep='\n')

if __name__=='__main__':
    main()
