"""Plot the matched lensed CMB and lens-potential response."""
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
BASE=Path(__file__).resolve().parent
def spectra(n):
    p=BASE/'runs'/n/'Dl.csv'
    if not p.exists():p=BASE/f'{n}_Dl.csv'
    return np.loadtxt(p,delimiter=',',skiprows=1)
r=spectra('reference');w=spectra('weak');l=r[:,0]
fig,(a,b)=plt.subplots(2,1,figsize=(7.15,4.75),gridspec_kw={'height_ratios':[1.4,1]},constrained_layout=True)
a.plot(l,100*(w[:,1]/r[:,1]-1),lw=1.1,color='#153c69',label='TT')
a.plot(l,100*(w[:,3]/r[:,3]-1),lw=.95,color='#b44e23',label='EE')
a.plot(l,100*(w[:,2]-r[:,2])/np.sqrt(r[:,1]*r[:,3]),lw=.95,ls='--',color='#17816a',label=r'TE / $\sqrt{\mathrm{TT}\,\mathrm{EE}}$')
a.set(ylabel='Change (%)',xlim=(2,2600),xlabel=r'Temperature and polarisation multipole $\ell$')
a.legend(frameon=False,ncol=3,fontsize=9)
b.plot(l,100*(w[:,4]/r[:,4]-1),color='#6e4c94',lw=1.6)
b.set(xscale='log',xlim=(2,2600),ylabel=r'$\Delta C_L^{\phi\phi}/C_L^{\phi\phi}$ (%)',xlabel=r'Lensing multipole $L$')
for ax in (a,b):
    ax.axhline(0,color='.55',lw=.6)
    ax.spines[['top','right']].set_visible(False)
fig.savefig(BASE/'boltzmann_spectra.pdf')
