"""Summarise controls for the matched linear CMB and lensing benchmarks."""
import json
from pathlib import Path
import numpy as np
from check_conservation import verify
ROOT=Path(__file__).resolve().parent
def load(name):
    return np.loadtxt(ROOT/'runs'/name/'Dl.csv',delimiter=',',skiprows=1)
def main():
    r,w=load('reference'),load('weak');ell=r[:,0]
    mask=(ell>=30)&(ell<=2500)
    scale=r[:,1:5].copy()
    scale[:,1]=np.sqrt(r[:,1]*r[:,3])
    def resp(a,b):
        return (a[:,1:5]-b[:,1:5])/scale
    response=resp(w,r)
    out={'response_order':['TT','TE_over_sqrt_TTEE','EE','phiphi'],
         'conservation':verify(), 'ell_range_for_controls':[30,2500],
         'native_reference_max':np.abs(resp(load('native'),r)).max(axis=0).tolist(),
         'controls':{}}
    for test in ('early','precise','floor2650000','floor6500000'):
        candidate=resp(load(test+'_weak'),load(test+'_reference'))
        diff=(candidate-response)[mask]
        out['controls'][test]={'max_absolute_change':np.max(abs(diff),axis=0).tolist(),
                               'median_absolute_change':np.median(abs(diff),axis=0).tolist()}
    half=resp(load('half'),r)[mask]
    out['radius128_least_squares_response_ratio']=(np.sum(response[mask]*half,axis=0)/np.sum(response[mask]**2,axis=0)).tolist()
    rr,ww=load('exactrad_reference'),load('exactrad_weak')
    er=rr[:,1:5].copy()
    er[:,1]=np.sqrt(rr[:,1]*rr[:,3])
    out['exact_radiation_relative_response_max_change']=np.max(abs(((ww[:,1:5]-rr[:,1:5])/er-response)[mask]),axis=0).tolist()
    out['by_ell']={int(l):response[int(l)-2].tolist() for l in (2,10,100,220,600,1000,1600,2000,2500,3000)}
    ic={}
    for mode in ('ic_trace','floor2650000_weak','floor6500000_weak'):
        d=np.array([[float(e) for e in s.split()[1:]] for s in (ROOT/'runs'/mode/'class.log').read_text().splitlines() if s.startswith('WARD_IC')])
        k,a,L,x=d.T
        mMpc=(1e-20*64/x)/6.394931915e-30
        ratio=mMpc/(L/a)
        ic[mode]={'modes':len(k),'kmax_Mpc^-1':float(max(k)),'max_k_over_aH':max(k/L),
                  'min_m_over_H':min(ratio),'min_m_over_H_k_le_0.3':min(ratio[k<=.3]),
                  'min_m_over_H_k_le_0.2':min(ratio[k<=.2]),
                  'max_wave_pressure_over_H2_at_IC':max((k**2/(2*a*mMpc*L))**2),
                  'latest_earliest_initial_redshifts':[min(1/a-1),max(1/a-1)]}
    out['initial_conditions']=ic
    (ROOT/'validation.json').write_text(json.dumps(out,indent=2)+'\n')
if __name__=='__main__':main()
