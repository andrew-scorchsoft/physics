"""Visual summary of observed canonical-forest fit. Run alongside the three CSV files."""
import csv
import numpy as np
import matplotlib.pyplot as plt
from pathlib import Path
from matplotlib.ticker import ScalarFormatter

root=Path(__file__).resolve().parent
def rows(name):
    with (root/name).open() as f: return list(csv.DictReader(f))
pub=rows('pure_fdm_profile.csv'); ours=rows('measured_flux_multistart.csv'); null=rows('redshift_test.csv')
c=min(float(o['total_chi2']) for o in null if o['case']=='common')
x=np.array([10**float(o['log10_mass_eV']) for o in pub]); t=[float(o['t_obs']) for o in pub]; q=[float(o['neyman_q95']) for o in pub]
fig,ax=plt.subplots(figsize=(6,3.05),layout='constrained')
ax.plot(x,t,color='#195b70',label='Released flux profile',lw=1.8)
ax.plot(x,q,color='#a34a29',label='Simulation-calibrated threshold',dashes=(3,2),lw=1.6)
ax.scatter([10**float(o['log10_mass_eV']) for o in ours],[float(o['total_chi2'])-c for o in ours],s=20,facecolor='white',edgecolor='#111',linewidth=.9,label='Direct fit to 48 flux measurements',zorder=4)
ax.set_xscale('log');ax.set_yscale('symlog',linthresh=3);ax.set_ylim(-.3,650);ax.set_xlim(0.95e-23,1.06e-19)
ax.set_yticks([0,1,3,10,100,500],labels=['0','1','3','10','100','500']);ax.set_xlabel('Constant phase mass (eV)');ax.set_ylabel('Profile statistic');ax.legend(frameon=False,fontsize=8)
ax.grid(axis='y',alpha=.18);ax.spines[['top','right']].set_visible(False)
fig.savefig(root/'forest_profile.pdf');fig.savefig(root/'forest_profile.png',dpi=180)
