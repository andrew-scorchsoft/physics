"""Review figures from the bundled measurement summaries."""
import json
import numpy as np
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator
ROOT = Path(__file__).resolve().parent
def read(rel):
    return json.loads((ROOT/rel).read_text())
plt.rcParams.update({'font.size':9, 'font.family':'DejaVu Sans','axes.spines.top':False,'axes.spines.right':False})
colours = ['#186665','#b45428','#223c58']
est=read('witness/sky.json')['estimates']
names=['V residual','classical dipole','V residual + dipole']
display=['WMAP residual','Artificial dipole','WMAP + dipole']
fig, ax=plt.subplots(figsize=(6.8,2.4),layout='constrained')
y=np.arange(3)
for offset,k,c,l in [(-.105,'sep',colours[1],'Separate sky cuts for each pair'),(.105,'common',colours[0],'Same sky rotations for all four pairs')]:
    ax.scatter([abs(est[n][k]['S']) for n in names],y+offset,label=l,color=c,s=35,zorder=3)
ax.axvline(2,ls='--',color='#777777',lw=1)
ax.set(yticks=y,yticklabels=display,xlim=(-.08,2.74),ylim=(-.65,2.85),xlabel='Absolute CHSH combination')
ax.grid(axis='x',alpha=.18)
ax.legend(loc='upper left',fontsize=8,frameon=False)
fig.savefig(ROOT/'figures/sky.pdf',bbox_inches='tight')
plt.close(fig)

results=read('dynamics/eg_results.json')['act']
fig,axes=plt.subplots(1,2,figsize=(7.,2.6),layout='constrained',sharey=True)
for ax,key,title in zip(axes,['cmass','lowz'],['CMASS galaxies, z = 0.555','LOWZ galaxies, z = 0.316']):
    result=results[key]; lo,_,med,_,hi=result['quantiles']['Combined']
    ax.axhspan(lo,hi,color='#dce8ed',label='Central 95% of published curve')
    ax.axhline(med,color='#586e78',lw=.8,ls='--')
    q=np.linspace(0,1,121)
    for index,(name,label,colour) in enumerate(zip(['LCDM','designer-1.2','designer-1.8'],['Flat ΛCDM','v10, initial radius 1.2b','v10, initial radius 1.8b'],['#263b55','#176962','#a6542d'])):
        model=result['models'][name]
        e0,e1=model['EG_local_q']['0.0'],model['EG_local_q']['1.0']
        ax.plot(q,1/((1-q)/e0+q/e1),color=colour,ls=['-','--',':'][index],lw=1.8,label=label)
    ax.set(xlim=(0,1),xlabel='Dark-phase weight in tracer velocity',title=title)
    ax.yaxis.set_major_locator(MaxNLocator(6));ax.grid(axis='y',alpha=.18)
axes[0].set_ylabel('Lensing-to-velocity ratio $E_G$')
axes[0].legend(loc='upper right',frameon=False,fontsize=6.4)
fig.savefig(ROOT/'figures/growth.pdf',bbox_inches='tight')
