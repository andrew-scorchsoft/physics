"""Coherent bound-tracer dynamics in two prescribed Ward v10 cosmologies.

Run 'python halo_memory.py' beside the Wenzl Figure 16 posterior CSV files.
Writes halo_results.json and halo_examples.csv, requiring numpy and scipy.
"""
from csv import DictWriter
from pathlib import Path
import json
import numpy as np
from scipy.integrate import cumulative_trapezoid, quad, solve_ivp
from scipy.optimize import brentq

OUT = Path(__file__).resolve().parent
OB, OC, OMEGA_M = 0.05, 0.25, 0.30
N0 = np.log(.25)
BINS = {'CMASS': .555, 'LOWZ': .316}


def hubble(a):
    return np.sqrt(OMEGA_M/a**3 + 1 - OMEGA_M)


def moments(n):
    a = np.exp(n)
    E = hubble(a)
    factor = 1./(a**3*E**2)
    return E, OB*factor, OC*factor, -1.5*OMEGA_M*factor


def rates(n,x,db,dc):
    _,ob,ocref,h = moments(n)
    oc = ocref/x
    gx = np.sqrt(3*ocref*(1-1/x))
    return gx, h, -gx/x, 1.5*(ob*db+oc*dc), 3*oc*dc/x**2


def initial_growth():
    a=np.exp(N0)
    H,_,_,h = moments(N0)
    integral = quad(lambda t: (t*hubble(t))**-3, 0, a, epsabs=1e-14)[0]
    return h+1/(a**2*H**3*integral)


def backgrounds(xi, phase_seed=1., growth_scale=1.):
    g = growth_scale*initial_growth()
    def rhs(n,y):
        x,db,vb,dc,vc=y
        xp,h,d,S,F = rates(n,x,db,dc)
        return [xp,vb,S-(2+h)*vb,vc,S+F-(2+h+d)*vc]
    r = solve_ivp(rhs,(N0,0.),[xi,1.,g,phase_seed,g*phase_seed],
                  dense_output=True,rtol=2e-11,atol=3e-13,method='DOP853')
    assert r.success
    return r.sol


def intervals(label):
    raw = np.genfromtxt(OUT / f'wenzl_{label.lower()}.csv',delimiter=',',names=True,
                        dtype=None, encoding='utf8')
    d=raw[raw['curve']=='Combined']
    x=np.linspace(d['eg'].min(),d['eg'].max(),40001)
    p=np.interp(x,d['eg'],d['density'])
    cdf=cumulative_trapezoid(p,x,initial=0)
    return np.interp([.025,.15865,.5,.84135,.975],cdf/cdf[-1],x)


def halo_mass(x, ratio):
    """Measured in fixed baryonic rest mass units, ratio = N_c * m(x=1) / M_b."""
    return 1+ratio/x


def response(bg, obs, formation, ratio, s):
    no,nf=-np.log1p(obs),-np.log1p(formation)
    if nf>no+1e-13 or nf<N0-1e-13:
        raise ValueError('Formation must lie between the observed epoch and z=3.')
    x,db,vb,dc,vc = bg(no)
    xf,_,vbf,_,vcf = bg(nf)
    mf,mo=halo_mass(xf,ratio),halo_mass(x,ratio)
    q, qf = (mo-1)/mo, (mf-1)/mf
    if s=='inherited':
        s=qf
    G = np.exp(2*(nf-no))*hubble(np.exp(nf))/hubble(np.exp(no))*mf/mo
    dm,dmf=vc-vb,vcf-vbf
    v_mix=vb+q*dm
    v=v_mix+G*(s-qf)*dmf
    L=OB*db+OC*dc/x
    return {'EG':L/v,'memory':G, 'q_obs':q, 'q_f':qf,'velocity':v,
            'effective_q':(v-vb)/dm,'q_to_velocity':G*dmf/dm,
            'vel_suppression':1.-v/v_mix}


def integrated(bg, obs, formation, ratio, s):
    """Directly integrate the halo Euler equation as an independent memory check."""
    no,nf=-np.log1p(obs),-np.log1p(formation)
    xf,_,vb,_,vc=bg(nf)
    if s=='inherited':
        s=ratio/(xf+ratio)
    def rhs(n,v):
        x,db,_,dc,_=bg(n)
        _,h,d,S,F=rates(n,x,db,dc)
        q=ratio/(x+ratio)
        return S+q*F-(2+h+q*d)*v
    result=solve_ivp(rhs,(nf,no),[vb+s*(vc-vb)],rtol=1e-11,atol=2e-13,method='DOP853')
    assert result.success
    return result.y[0,-1]


def threshold(bg, obs, ratio, s, low):
    """Largest allowable z_f for EG >= the lower central 95 percent edge."""
    grid=np.linspace(obs,3,121)
    def diff(z):
        return response(bg,obs,z,ratio,s)['EG']-low
    values=[diff(z) for z in grid]
    if min(values)>=0:
        return 3.
    if max(values)<0:
        return None
    switches=np.where(np.array(values[1:])*values[:-1]<=0)[0]
    if len(switches)!=1 or values[0]<0:
        raise ValueError('Threshold is not a single upper formation-redshift limit.')
    i=switches[0]
    return brentq(diff,grid[i],grid[i+1],xtol=1e-12)


def main():
    summary={'sources':{'Wenzl_et_al':'https://doi.org/10.1103/PhysRevD.111.043535'},
             'inputs':{'Omega_b':OB,'Omega_c_ref':OC,'a_initial':.25,
                       'ratio_reference':OC/OB},'data':{},'models':{}}
    rows=[]
    max_error=0.
    for label,z in BINS.items():
        summary['data'][label]={'z':z,'quantiles':intervals(label).tolist()}
    for xi in (1.2,1.8):
        bg=backgrounds(xi)
        limits={}
        for label,z in BINS.items():
            no=-np.log1p(z)
            x,db,vb,dc,vc=bg(no)
            L=OB*db+OC*dc/x
            low=intervals(label)[0]
            qlim=(L/low-vb)/(vc-vb)
            out={'q_max_inherited':qlim, 'cosmic_q_at_obs':(OC/OB)/(x+OC/OB),
                 'inherited_reference_EG':response(bg,z,2.,OC/OB,'inherited')['EG'],
                 'baryon_EG':L/vb, 'phase_EG':L/vc,
                 'two_population_min_baryon_tracer_weight':1-qlim/((OC/OB)/(x+OC/OB)),
                 'ratios':{}}
            for ratio in (OC/OB,4*x,x):
                rlabel=('reference' if ratio==OC/OB else
                        ('80_percent_at_obs' if ratio==4*x else '50_percent_at_obs'))
                q = ratio/(x+ratio)
                out['ratios'][rlabel]={
                    'present_bin_q':q,
                    'largest_z_form_baryon_seed':threshold(bg,z,ratio,0.,low),
                    'largest_z_form_quarter_phase_seed':threshold(bg,z,ratio,.25,low),
                    'min_bulk_speed_reduction_to_enter_95':1-(L/low)/(vb+q*(vc-vb))}
                for zf in (z,.65,.8,1.,1.5,2.,3.):
                    for seed in ('inherited',0.,.25,1.):
                        pred=response(bg,z,zf,ratio,seed)
                        vi=integrated(bg,z,zf,ratio,seed)
                        max_error=max(max_error,abs(vi/pred['velocity']-1))
                        r=pred['q_to_velocity']
                        smax=(pred['q_f']+(qlim-q)/r if abs(r)>1e-12 else None)
                        rows.append(dict(x_i=xi,sample=label,z=z,z_f=zf,
                                         halo_composition=rlabel,formation_seed=seed,
                                         **pred,s_max_for_lower_95=smax))
            limits[label]=out
        summary['models'][str(xi)]=limits
    summary['max_com_velocity_relative_error']=max_error
    assert max_error<1e-8
    for xi in (1.2,1.8):
        for label,z in BINS.items():
            grid=[]
            for ds in (.8,1.,1.2):
                for vs in (.7,1.,1.3):
                    bg=backgrounds(xi,ds,vs)
                    inherited=response(bg,z,1.,OC/OB,'inherited')['EG']
                    grid.append({'phase_seed':ds,'rate_seed':vs,'inherited_EG':inherited,
                                 'baryon_at_z1_EG':response(bg,z,1.,OC/OB,0.)['EG']})
            summary['models'][str(xi)][label]['initial_growth_sensitivity']=grid
    with (OUT/'halo_examples.csv').open('w') as f:
        w=DictWriter(f,fieldnames=rows[0].keys())
        w.writeheader()
        w.writerows(rows)
    (OUT/'halo_results.json').write_text(json.dumps(summary,indent=2)+'\n')


if __name__=='__main__':
    main()
