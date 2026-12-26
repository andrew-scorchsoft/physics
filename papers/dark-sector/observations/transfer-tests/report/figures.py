"""Figures for the transfer and entanglement note. Run with Python and Matplotlib."""
import csv
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
plt.rcParams.update({"font.size": 10, "axes.spines.right": False, "axes.spines.top": False,
                     "pdf.fonttype": 42})
blue, orange, green = '#215472', '#985026', '#20685d'

def force_plot():
    with (ROOT/'further-tests/local-gravity/warp_refit.csv').open() as f:
        old=[float(r['alpha0']) for r in csv.DictReader(f)
             if r['history']!='constant' and r['calibration']=='fiducial']
    with (ROOT/'transfer-tests/survivor/survivor-history.csv').open() as f:
        weak=float(next(csv.DictReader(f))['pair_force_alpha'])
    vals=np.array([100*old[0],100*old[1],100*weak])
    fig,ax=plt.subplots(figsize=(6.45,1.72),layout='constrained')
    ax.set_xscale('log')
    ax.axvspan(0.02,0.17,color='#e6f1ed')
    ax.axvline(0.17,color=green,linewidth=1.2)
    ax.text(0.19,1.64,"Survey envelope 0.17%",color=green,fontsize=8)
    for y,val,col in zip([2,1,0],vals,[blue,blue,orange]):
        ax.plot(val,y,'o',c=col,ms=7)
        ax.annotate(f'{val:.3f}%' if val<1 else f'{val:.1f}%',(val,y),xytext=(7,0),
                    textcoords='offset points',va='center',fontsize=9,color=col)
    ax.set(yticks=[0,1,2],yticklabels=['Weak example','v10 example 2','v10 example 1'],
           ylim=(-.42,2.48),xlim=(.02,100),xlabel='Extra force relative to Newtonian gravity (%)')
    ax.tick_params(axis='y',length=0)
    ax.grid(axis='x',alpha=.18)
    fig.savefig(HERE/'force.pdf',metadata={'CreationDate':None,'ModDate':None})
    plt.close(fig)

def witness_plot():
    # Compare the three analytic four-mode cases at mean N=2.
    # The separable mimic is a product of x- and y-group squeezed states, n=1/2.
    cats=['Entangled, fixed count','Dephased, fixed count','Separable, fluctuating count','Classical particle pairs']
    fig,axes=plt.subplots(1,2,figsize=(7,2.05),layout='constrained',width_ratios=[1,1])
    phase_mean=.5
    for ax,values,cap,lab in zip(axes,[[.5,1,.5,.5],[0,0,8*phase_mean*(1+phase_mean),0]],
                                  [1.17,7.2],['Density power / mean count','Particle-count variance']):
        y=np.arange(4)
        ax.barh(y,values,color=[blue,'#718087',orange,'#526449'],height=.40)
        for i,v in enumerate(values):
            ax.text(v+.025*cap,i,f'{v:g}',va='center',fontsize=9)
        ax.set(xlim=(0,cap),ylim=(3.48,-.48),yticks=y,xlabel=lab)
        ax.set_yticklabels(cats if ax is axes[0] else ['']*4)
        ax.tick_params(axis='y',length=0)
        ax.spines['left'].set_visible(False)
    fig.savefig(HERE/'witness.pdf',metadata={'CreationDate':None,'ModDate':None})
    plt.close(fig)

if __name__=='__main__':
    force_plot()
    witness_plot()
