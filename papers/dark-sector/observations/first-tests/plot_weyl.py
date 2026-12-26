"""Generate the lensing comparison from the primary conservative DES Y3 extraction."""
from pathlib import Path
import json
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from growth.weyl_growth import MODEL_NAMES, solve

base = Path(__file__).resolve().parent
mom = json.loads((base/'growth/weyl_moments.json').read_text())['noprior_pess']
res = json.loads((base/'growth/weyl_results.json').read_text())
z = np.array(res['redshifts'])
zline = np.linspace(z[0]-.015, z[-1]+.015, 180)
fits = res['fits']['noprior_pess']
fig, ax=plt.subplots(figsize=(6.25,2.4),layout='constrained')
for key, label, colour, style in zip(MODEL_NAMES, ('Flat ΛCDM', 'v10, initial radius 1.2b', 'v10, initial radius 1.8b'),
                                     ('#355065','#b45720','#226f73'), ('-','--',':')):
    ax.plot(zline, fits[key]['amplitude']*solve(key)[0](zline),style,color=colour,lw=1.8,label=label)
ax.errorbar(z,mom['mean'],yerr=np.sqrt(np.diag(mom['cov'])),fmt='o',capsize=3,markersize=4.5,
            color='#242628',label='DES Y3 reconstruction',zorder=5)
ax.set(xlabel='Redshift',ylabel='Weyl amplitude $\\hat{J}$',ylim=(.245,.54))
ax.spines[['right','top']].set_visible(False)
ax.grid(axis='y',alpha=.18)
ax.legend(loc='upper left',frameon=False,ncol=2,fontsize=7.5)
fig.savefig(base/'figures/weyl.pdf',bbox_inches='tight')
