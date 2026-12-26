"""Plot released microwave temperature bandpowers and the fixed-background examples."""
from pathlib import Path
import csv
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import ScalarFormatter
import numpy as np

HERE=Path(__file__).resolve().parent
BASE=HERE.parent
plt.rcParams.update({'axes.spines.right':False,'axes.spines.top':False,'font.size':9,'pdf.fonttype':42})
COLS=['#225a76','#a6522f']

def skyplot():
    with (BASE/'acoustic/bandpowers.csv').open() as f:
        rows=list(csv.DictReader(f))
    fig,ax=plt.subplots(figsize=(6.6,2.15),layout='constrained')
    for i,name in enumerate(['ACT_DR6_2025','SPT-3G_D1_2025']):
        pts=[(float(row['ell']),float(row['D_ell_uK2']),float(row['sigma_uK2']))
             for row in rows if row['experiment']==name and 600<=float(row['ell'])<=1625]
        ell,power,err=np.array(pts).T
        ax.errorbar(ell,power,yerr=err,fmt=['o-','s--'][i],color=COLS[i],lw=1.3,ms=3,
                    label=['Atacama Cosmology Telescope','South Pole Telescope'][i])
    ax.set(xlabel=r'Angular multipole $\ell$',ylabel=r'Temperature power ($\mu$K$^2$)',xlim=(590,1640))
    ax.legend(frameon=False,fontsize=8)
    ax.grid(axis='y',color='#ddd',alpha=.7)
    fig.savefig(HERE/'microwave.pdf',metadata={'CreationDate':None,'ModDate':None})
    plt.close(fig)

def onset():
    with (BASE/'early/onset-sweep.csv').open() as f:
        rows=list(csv.DictReader(f))
    z=np.array([float(r['zj']) for r in rows])
    upper=np.array([float(r['100theta_causal_upper_z500']) for r in rows])
    select=z<=200
    fig,ax=plt.subplots(figsize=(6.5,1.95),layout='constrained')
    ax.semilogx(z[select],upper[select],'o-',color=COLS[0],ms=3.3,label='Upper bound from light travel')
    ax.axhline(1.04109,color=COLS[1],ls='--',label='Planck acoustic angular scale')
    ax.axvline(38.895,color='#70838a',ls=':',alpha=.85)
    ax.annotate('Crossing near 39',(38.895,1.04109),xytext=(50,.45),
                arrowprops={'arrowstyle':'-','color':'#666'},fontsize=8)
    ax.set(xlabel='Redshift where the early continuation starts',ylabel=r'$100 \theta$ (radians)',xlim=(2.7,225),ylim=(0,3.05))
    ax.set_xticks([3,10,30,100,200])
    ax.xaxis.set_major_formatter(ScalarFormatter())
    ax.legend(loc='upper left',frameon=False,fontsize=8)
    fig.savefig(HERE/'continuation.pdf',metadata={'CreationDate':None,'ModDate':None})
    plt.close(fig)

if __name__=='__main__':
    skyplot()
    onset()
