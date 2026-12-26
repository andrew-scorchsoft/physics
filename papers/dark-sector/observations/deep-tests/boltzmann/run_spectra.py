"""Run the benchmark pair or its numerical controls using a patched CLASS binary."""
from pathlib import Path
import os,subprocess,sys
from spectra_io import export

BASE=Path(__file__).resolve().parent
def run(name,model,extra='',env=None,driver=None):
    params=(BASE/'base.ini').read_text().replace('l_max_scalars = 2600','l_max_scalars = 3100')
    if name.startswith('exactrad_'):
        params=params.replace('N_ur = 3.035','N_ur = 3.038218722627769')
    out=BASE/'runs'/name
    out.mkdir(parents=True,exist_ok=True)
    ini=out/'run.ini'
    ini.write_text(params+f'root = {out}/spectra_\noverwrite_root = yes\n'+extra)
    actual=dict(os.environ,WARD_MODEL=model,OMP_NUM_THREADS=os.environ.get('WARD_THREADS','2'))
    actual.update(env or {})
    with (out/'class.log').open('w') as f:
        subprocess.run([str(driver or BASE/'class-ward'),str(ini)],env=actual,cwd=BASE,check=True,
                       stdout=f,stderr=subprocess.STDOUT)
    native=out/'spectra__cl_lensed.dat'
    assert native.is_file(),list(out.glob('*.dat'))
    export(native,out/'Dl.csv')
    return out/'Dl.csv'

if __name__=='__main__':
    name=sys.argv[1]
    tests={
        'reference':('reference','',{}),'weak':('weak','',{}),
        'native':('reference','',{}),
        'half':('weak','',{'WARD_X0':'128.','WARD_F0':str(1/(1+.25*(1/.999-1)))}),
        'early_reference':('reference','start_large_k_at_tau_h_over_tau_k = 0.035\nstart_small_k_at_tau_c_over_tau_h = 0.00075\n',{}),
        'early_weak':('weak','start_large_k_at_tau_h_over_tau_k = 0.035\nstart_small_k_at_tau_c_over_tau_h = 0.00075\n',{}),
        'precise_reference':('reference','tol_perturbations_integration = 2.e-6\nl_linstep = 20\nl_logstep = 1.09\nk_per_decade_for_pk = 30\n',{}),
        'precise_weak':('weak','tol_perturbations_integration = 2.e-6\nl_linstep = 20\nl_logstep = 1.09\nk_per_decade_for_pk = 30\n',{}),
    }
    for model in ('reference','weak'):
        tests['exactrad_'+model]=(model,'',{})
    tests['ic_trace']=('weak','',{'WARD_IC_TRACE':'1','OMP_NUM_THREADS':'1'})
    for cutoff in (2650000,6500000):
        for model in ('reference','weak'):
            tests[f'floor{cutoff}_{model}']=(model,'',{'WARD_IC_ZMAX':str(cutoff),'WARD_IC_TRACE':'1','OMP_NUM_THREADS':'1'})
    print(run(name,*tests[name],driver=BASE/'class-reference' if name=='native' else None))
