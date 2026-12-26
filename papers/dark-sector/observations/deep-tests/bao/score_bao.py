#!/usr/bin/env python3
"""Held-out DESI fits at frozen compressed-Planck profile points."""
import argparse, csv, hashlib, json, os, re, subprocess, tempfile
from pathlib import Path
import numpy as np
from scipy.integrate import quad
from scipy.interpolate import CubicSpline
from scipy.linalg import solve_triangular

HERE=Path(__file__).resolve().parent
SHA={'mean':'9ac154ab583ce759c0f7eef3c978c7c70a6ead2d18774caceadf1a350a640585',
     'cov':'252a143274c8a07c78694c119617d36594f6d7965d00319ca611c6ffb886e509'}

def native(params,model,args,z,kinds):
    root={'reference':args.reference_binary,'weak':args.weak_binary}[model].resolve()
    with tempfile.TemporaryDirectory() as td:
        td=Path(td);ini=td/'case.ini'
        values=dict(h=params['H0']/100,omega_b=params['omega_b'],omega_cdm=params['omega_c_ref'],
                    T_cmb=2.7255,N_ur=3.035,YHe=.2454,tau_reio=params['tau'],
                    gauge='newtonian',output='tCl',l_max_scalars=5,thermodynamics_verbose=1,
                    **{'write background':'yes','overwrite_root':'yes','root':str(td/'run')})
        ini.write_text(''.join(f'{k} = {v}\n' for k,v in values.items()))
        env=os.environ.copy();env.update(WARD_MODEL=model,OMP_NUM_THREADS='1',WARD_X0='64',WARD_F0='.999')
        out=subprocess.run([str(root),str(ini)],cwd=args.class_source,env=env,check=True,
                           capture_output=True,text=True).stdout
        rd=float(re.search(r'with comoving sound horizon rs = ([\d.]+)',out).group(1))
        zd=float(re.search(r'baryon drag stops at z = ([\d.]+)',out).group(1))
        # CLASS 3.3.4 background columns are specified in its header.
        filepath=next(td.glob('*background.dat'))
        with filepath.open() as f:
            labels=f.readline()+f.readline()+f.readline()+f.readline()
        for claim in [r'4:H \[1/Mpc\]',r'5:comov\. dist\.',r'18:Omega_r\(z\)',r'19:Omega_m\(z\)']:
            assert re.search(claim,labels),labels
        red,h,dm,omega_r,omega_m=np.loadtxt(filepath,skiprows=4,usecols=[0,3,4,17,18],unpack=True)
        take=red<4;red=red[take][::-1];dh=1/h[take][::-1];dm=dm[take][::-1]
        om,orr=omega_m[-1],omega_r[-1]
        dh_cl=CubicSpline(red,dh)(z);dm_cl=CubicSpline(red,dm)(z)
        dv=(dm_cl**2*z*dh_cl)**(1/3)
        native_dist=np.select([kinds=='DH_over_rs',kinds=='DM_over_rs',kinds=='DV_over_rs'],
                              [dh_cl,dm_cl,dv],default=np.nan)
        # Direct Friedmann quadrature includes the exact CLASS radiation today.
        h0=values['h']*100
        def einv(t): return (orr*(1+t)**4+om*(1+t)**3+1-om-orr)**(-.5)
        dhi=299792.458/h0*einv(z);dmi=np.array([299792.458/h0*quad(einv,0,r,epsabs=1e-12)[0] for r in z])
        dvi=(dmi*dmi*dhi*z)**(1/3)
        independent=np.select([kinds=='DH_over_rs',kinds=='DM_over_rs',kinds=='DV_over_rs'],
                              [dhi,dmi,dvi],default=np.nan)
        err=max(abs(native_dist/independent-1))
        assert err<1e-8 and abs(om-(params['omega_b']+params['omega_c_ref'])/values['h']**2)<1e-9
        return dict(Omega_m_ref=om,Omega_r=orr,z_drag=zd,rs_drag_Mpc=rd,
                    H0=h0,h_rd_Mpc=values['h']*rd,native_analytic_distance_max_fraction=err),native_dist

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--reference-binary',type=Path,required=True);ap.add_argument('--weak-binary',type=Path,required=True)
    ap.add_argument('--class-source',type=Path,required=True)
    ap.add_argument('--parameter-file',type=Path,default=HERE/'planck-points.json')
    args=ap.parse_args()
    for name,sha in SHA.items():
        assert hashlib.sha256((HERE/'data'/(name+'.txt')).read_bytes()).hexdigest()==sha
    data=np.loadtxt(HERE/'data/mean.txt',dtype=str,skiprows=1);z=data[:,0].astype(float);y=data[:,1].astype(float);kinds=data[:,2]
    cov=np.loadtxt(HERE/'data/cov.txt');L=np.linalg.cholesky(cov)
    assert np.all(cov[z[:,None]!=z[None,:]]==0)  # whited rows can be assigned to whole redshift blocks
    def white(x):return solve_triangular(L,x,lower=True)
    def chi(t):q=white(y-t);return float(q@q)
    pars={(r['scope'],r['model']):r['parameters'] for r in json.loads(args.parameter_file.read_text())}
    native_case={}; results={};preds={}
    for s,m in [('seed','reference'),('seed','weak'),('full','reference'),('full','weak')]:
        native_case[s,m]=native(pars[s,m],m,args,z,kinds)
    rd_ref=native_case['full','reference'][0]['rs_drag_Mpc']
    for (s,m),(d,dist) in native_case.items():
        tag=f'{s}_{m}';t=dist/d['rs_drag_Mpc'];tw=white(t);yw=white(y)
        scale_hat=(tw@yw)/(tw@tw);scale_se=1/np.sqrt(tw@tw);rs_fit=d['rs_drag_Mpc']/scale_hat
        results[tag]=dict(d,physical_chi2=chi(t),common_ref_ruler_chi2=chi(dist/rd_ref),
                profiled_scale_chi2=chi(t*scale_hat),scale_hat=scale_hat,scale_se=scale_se,
                profiled_rd_Mpc=rs_fit,profiled_h_rd_Mpc=pars[s,m]['H0']/100*rs_fit,
                block_chi2={str(red):float(np.sum(white(y-t)[z==red]**2)) for red in np.unique(z)})
        preds[tag]=t
    gap=preds['full_weak']-preds['full_reference'];sq=white(gap)@white(gap)
    scores={k:results['full_weak'][k]-results['full_reference'][k] for k in
            ['physical_chi2','common_ref_ruler_chi2','profiled_scale_chi2']}
    scores.update(full_predicted_vector_covariance_separation=np.sqrt(sq),
                  seed_prediction_max_absolute_difference=max(abs(preds['seed_weak']-preds['seed_reference'])))
    assert scores['seed_prediction_max_absolute_difference']<1e-9
    with (HERE/'distance-predictions.csv').open('w') as f:
        w=csv.writer(f,lineterminator='\n');w.writerow(['z','quantity','data','marginal_sigma',*preds])
        w.writerows(zip(z,kinds,y,np.sqrt(np.diag(cov)),*preds.values()))
    (HERE/'bao-results.json').write_text(json.dumps(dict(points=results,weak_minus_reference=scores),indent=2)+'\n')
    print(json.dumps(dict(points=results,weak_minus_reference=scores),indent=2))
if __name__=='__main__':main()
