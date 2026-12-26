#!/usr/bin/env python3
"""Summarise measured likelihood changes and draw model differences in Planck measurement units."""
import csv
import json
from pathlib import Path
import numpy as np
from scipy.linalg import solve_triangular
from cmb_likelihood import Planck


def main():
    import matplotlib
    matplotlib.use('Agg')
    from matplotlib import pyplot as plt
    here = Path(__file__).resolve().parent
    rows = json.loads((here/'precision'/'results.json').read_text())
    lookup = {(row['scope'],row['model']):row for row in rows}
    planck = Planck()
    widths = np.sqrt(np.diag(planck.cov))
    ell = planck.v['bin_ell']
    differences = {}
    summary = []
    predictions = {}
    for scope in ('seed','fixed','full'):
        reference,weak = (lookup[scope,m] for m in ('reference','weak'))
        models = {}
        for key in ('reference','weak'):
            cal = lookup[scope,key]['parameters']['A_planck']
            raw = np.load(here/'precision'/(scope+'_'+key+'_projected.npy'))
            models[key] = raw[:613]/cal**2
            predictions[scope,key] = models[key]
        delta = models['weak']-models['reference']
        white = solve_triangular(planck.L,delta,lower=True)
        differences[scope] = delta/widths
        contributions = np.subtract(weak['contributions'],reference['contributions'])
        summary.append([scope,reference['total'],weak['total'],weak['total']-reference['total'],
                        *contributions,float(np.linalg.norm(white))])
    with (here/'primary_comparison.csv').open('w',newline='') as handle:
        writer = csv.writer(handle)
        writer.writerow(['scope','reference_cost','weak_cost','delta','delta_high','delta_lowT',
                         'delta_lowE','delta_calibration','high_ell_model_distance_at_fit'])
        writer.writerows(summary)
    residual = (planck.v['data']-predictions['full','reference'])/widths
    fig,axes = plt.subplots(3,1,figsize=(7.2,5.2),layout='constrained',sharex=True)
    for ax,name,sl in zip(axes,['TT','TE','EE'],[slice(0,215),slice(215,414),slice(414,613)]):
        ax.axhline(0,color='#bbc0c4',lw=.7,zorder=0)
        ax.scatter(ell[sl],residual[sl],s=6,c='#a4a5a7',alpha=.62,linewidths=0,
                   label='Data minus fitted reference')
        ax.plot(ell[sl],differences['seed'][sl],c='#a14701',lw=1.4,
                label='Model difference at common seed')
        ax.plot(ell[sl],differences['full'][sl],c='#116579',lw=1.4,
                label='Model difference after full refit')
        ax.set_ylabel(name+'  '+r'$[\sigma_{b}]$')
        ax.spines[['top','right']].set_visible(False)
    axes[-1].set_xlabel(r'Multipole $\ell$')
    axes[0].legend(frameon=False,ncol=2,fontsize=7,loc='upper center')
    fig.savefig(here/'primary_bandpowers.pdf',bbox_inches='tight')
    for row in summary:print(row)


if __name__=='__main__':
    main()
