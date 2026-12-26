"""Summarise diagnostics and compare to the published DESI covariance."""
import csv
import hashlib
import json
from pathlib import Path

import numpy as np

HERE=Path(__file__).resolve().parent


def read(name):
    with (HERE/name).open() as f:
        return list(csv.DictReader(f))


def span(data,field):
    values=[float(r[field]) for r in data]
    return [min(values),max(values)]


def main():
    for which,h in [('mean','9ac154ab583ce759c0f7eef3c978c7c70a6ead2d18774caceadf1a350a640585'),
                    ('cov','252a143274c8a07c78694c119617d36594f6d7965d00319ca611c6ffb886e509')]:
        assert hashlib.sha256((HERE/f'desi-{which}.txt').read_bytes()).hexdigest()==h
    m=np.genfromtxt(HERE/'desi-mean.txt',usecols=1);c=np.loadtxt(HERE/'desi-cov.txt')
    sigma=np.sqrt(np.diag(c))/m
    mean_scale=100/(m@np.linalg.solve(c,m))**.5
    pk=read('ruler-fits.csv');fr=read('refined/ruler-fits.csv');conf=read('correlation-fits.csv')
    core=[r for r in pk if r['specification']=='0']
    high=[r for r in fr if r['specification']=='0']
    xi=[r for r in conf if r['amplitude_tilt']=='False'];tilt=[r for r in conf if r['amplitude_tilt']=='True']
    passed=[r for r in tilt if abs(float(r['recovered_minus'])-.995)<.0005
            and abs(float(r['recovered_plus'])-1.005)<.0005]
    failed=[r for r in tilt if r not in passed]
    controls=read('ruler-controls.csv')
    results={'fourier_primary_shift_pct':span(core,'shift_pct'),'fourier_all_shift_pct':span(pk,'shift_pct'),
             'fourier_primary_rms_logP':span(core,'rms_logP_residual'),
             'fourier_primary_residual_over_wiggle_rms':span(core,'residual_as_fraction_wiggle_rms'),
             'fourier_refined_all_shift_pct':span(fr,'shift_pct'),
             'max_main_base_vs_refined_percentage_points':max(abs(float(a['shift_pct'])-float(b['shift_pct'])) for a,b in zip(core,high)),
             'reference_injection_absolute_alpha_error':max(abs(float(r['error'])) for r in controls if r['injection_target']=='reference'),
             'weak_wiggle_injection_absolute_alpha_error':max(abs(float(r['error'])) for r in controls if r['injection_target']=='weak_wiggles'),
             'xi_constant_amplitude_shift_pct':span(xi,'corrected_shift_pct'),
             'xi_tilt_pass_count':len(passed),'xi_tilt_fail_count':len(failed),
             'xi_tilt_pass_shift_pct':span(passed,'corrected_shift_pct'),
             'xi_tilt_fail_shift_pct':span(failed,'corrected_shift_pct'),
             'xi_tilt_fail_injection_response':span(failed,'local_injection_response'),
             'DESI_lowest_diagonal_percent':float(100*min(sigma)),
             'DESI_common_scale_percent_from_published_mean_direction':float(mean_scale)}
    baryon_file=HERE/'baryons/ruler-fits.csv'
    if baryon_file.is_file():
        b=read('baryons/ruler-fits.csv'); results.update(
            baryon_primary_shift_pct=span([r for r in b if r['specification']=='0'],'shift_pct'),
            baryon_all_shift_pct=span(b,'shift_pct'))
    s=json.dumps(results,indent=2)+'\n'
    (HERE/'ruler-results.json').write_text(s);print(s,end='')


if __name__=='__main__':main()
