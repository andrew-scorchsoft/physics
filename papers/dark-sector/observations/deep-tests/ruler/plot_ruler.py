from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
from fit_ruler import HERE, templates, wiggle_guide
from summary import read

s=np.load(HERE/'matter.npz')
k=np.linspace(.035,.30,850)
fig,axes=plt.subplots(1,2,figsize=(9.0,3.25),gridspec_kw={'width_ratios':[1.45,1]})
for p,ls,c,l in [('reference','-','#344b67','Reference'),('weak','--','#a64224','Weak branch')]:
    f=templates('weak',p,.934,s);guide=wiggle_guide(f,.075)
    axes[0].plot(k,100*guide(k),ls,color=c,label=l,lw=1.7)
axes[0].axhline(0,color='0.76',lw=.6);axes[0].set_xlabel('Wavenumber $k$ [$h$ Mpc$^{-1}$]')
axes[0].set_ylabel('Oscillatory log-power contrast [%]');axes[0].legend(frameon=False)
x=read('ruler-fits.csv');y=read('correlation-fits.csv')
grp=[('Fourier, matter',[float(v['shift_pct']) for v in x]),
     ('Fourier, baryons',[float(v['shift_pct']) for v in read('baryons/ruler-fits.csv')]),
     ('Correlation peak',[float(v['corrected_shift_pct']) for v in y if v['amplitude_tilt']=='False']),
     ('Peak + tilt*',[float(v['corrected_shift_pct']) for v in y if v['amplitude_tilt']=='True'
                    and abs(float(v['recovered_minus'])-.995)<.0005 and abs(float(v['recovered_plus'])-1.005)<.0005])]
for i,(label,xs) in enumerate(grp):
    axes[1].plot([min(xs),max(xs)],[i,i],lw=4,color='#3e7784',solid_capstyle='round')
    axes[1].plot(np.median(xs),i,'o',ms=4,color='#172f43')
axes[1].axvline(0,color='0.6',lw=.8);axes[1].set_yticks(range(len(grp)),[g[0] for g in grp]);axes[1].invert_yaxis()
axes[1].set_xlabel('Fitted isotropic shift [%]')
for ax in axes:ax.spines[['right','top']].set_visible(False)
fig.tight_layout()
fig.savefig(HERE/'linear-ruler.pdf',bbox_inches='tight')
