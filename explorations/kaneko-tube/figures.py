"""Paper figures, using only the retained statistics and frozen predictions."""
from pathlib import Path
import csv
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator,FuncFormatter
import numpy as np
from reduce import windows
from analyse import load, group

mpl.rcParams.update({'font.size':9,'font.family':'DejaVu Sans','pdf.fonttype':42,
                    'axes.spines.top':False,'axes.spines.right':False,
                    'axes.edgecolor':'#9ab0bb','text.color':'#17354a',
                    'axes.labelcolor':'#17354a','xtick.color':'#17354a','ytick.color':'#17354a'})
ink,teal,red = '#17354a','#00756d','#ae4e24'
fig,axes=plt.subplots(1,2,figsize=(7.2,2.9),layout='constrained')
_,mid,t=windows(4200)
data=load(Path('stats'),4200,.03,1329000,18,4200,'tube')
trios=np.stack([group({k:v[i:i+3] for k,v in data.items()},mid,t) for i in range(0,18,3)])
for i,ax in enumerate(axes):
    x=np.arange(1,9)
    ax.axvspan(7.5,8.35,color='#e8efef',zorder=-1)
    ax.set(yscale='log',xticks=x,xlim=(.85,8.35),xlabel='Window')
    ax.set_title(['Six layers','Eight layers'][i],loc='left',fontweight='bold',size=10,color=ink)
    ax.grid(axis='y',color='#d8e1e4',linewidth=.55)
    z=trios[:,:,:,3*i]
    ax.plot(x,z[:,:,0].T,color=red,linewidth=.65,alpha=.42)
    for idx,col,label,mark in [(4,ink,'Element RMS','s'),(2,teal,'A','^'),(0,red,'K','o')]:
        ax.plot(x,np.exp(np.log(z[:,:,idx]).mean(0)),marker=mark,color=col,label=label,
                linewidth=1.55,markersize=3.7)
    ax.yaxis.set_major_locator(FixedLocator([.001,.002,.005,.01,.02,.05,.1,.2,.5]))
    ax.yaxis.set_major_formatter(FuncFormatter(lambda v,p:f'{v:g}'))
    ax.minorticks_off()
axes[0].set_ylabel('Amplitude · log scale')
low=min(ax.get_ylim()[0] for ax in axes)
high=max(ax.get_ylim()[1] for ax in axes)
for ax in axes:
    ax.set_ylim(low,high*1.55)
axes[0].legend(ncol=3,loc='upper left',frameon=False,fontsize=8,handlelength=1.1,
               columnspacing=.9,borderaxespad=.12,handletextpad=.4)
fig.savefig('signals.pdf',metadata={'CreationDate':None,'ModDate':None})
