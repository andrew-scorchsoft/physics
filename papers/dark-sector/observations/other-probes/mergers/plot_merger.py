#!/usr/bin/env python3
"""Render the Bullet Cluster posterior comparison in the fixed reference encounter."""
from pathlib import Path
import csv
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from bullet_encounter import geometry

root=Path(__file__).resolve().parent
records=list(csv.DictReader((root/'charge_grid.csv').open()));raw=dict(np.load(root/'merger_draws.npz'));axis=geometry(raw)[2]
obs=np.quantile((axis*np.c_[raw['dx'],raw['dy']]).sum(axis=1),[.16,.5,.84]);style=[('1.2','#1c5f83'),('1.8','#a64c2c')]
plt.rcParams.update({'font.size':9,'axes.spines.right':False,'axes.spines.top':False,'pdf.fonttype':42,'axes.titlelocation':'left'})
fig,(a,b)=plt.subplots(1,2,figsize=(7.7,3.15),layout='constrained')
a.axhspan(obs[0],obs[2],color='#676767',alpha=.19,label='Measured 16–84%');a.axhline(obs[1],color='#555555',lw=.9,ls=':')
for n,col in style:
    rr=[r for r in records if r['history']==n];v=lambda k:np.array([float(r[k]) for r in rr]);q=v('charge');lab=rf'$x_i={n}$'
    a.fill_between(q,v('para_p16'),v('para_p84'),color=col,alpha=.14);a.plot(q,v('para_median'),color=col,lw=1.8,label=lab)
    b.plot(q,v('ratio_3kpc'),color=col,lw=1.8,label=lab)
a.set(ylabel='BCG lead along the merger axis (kpc)',title='Measured and predicted separation',ylim=(-3,51));a.legend(frameon=False,fontsize=8,loc='upper right')
b.axhline(1,color='.4',lw=1,ls=':');b.set(yscale='log',ylim=(.01,2),ylabel='Evidence relative to centred model',title='Conditional test, 3 kpc scatter');b.legend(frameon=False,fontsize=8,loc='lower right')
for ax in (a,b):
    ax.set(xlim=(0,1),xlabel=r'Effective coupled fraction of the BCG, $q$');ax.grid(axis='y',lw=.45,color='.86');ax.set_axisbelow(True)
fig.savefig(root/'merger_figure.pdf',metadata={'CreationDate':None,'ModDate':None})
