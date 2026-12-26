#!/usr/bin/env python3
"""Render the observed-galaxy posterior and its conditional designer-family interpretation."""
from pathlib import Path
import numpy as np
from scipy.integrate import cumulative_trapezoid
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from drift_limit import excursion, radius
from local_gravity import WARP_ENVELOPE


out=Path(__file__).resolve().parent
values=np.genfromtxt(out/'warp_likelihood.csv',names=True,delimiter=',',deletechars='')
strength=values['effective_strength_today']
plt.rcParams.update({'font.size':9,'axes.spines.right':False,'axes.spines.top':False,
                     'axes.labelsize':10,'pdf.fonttype':42,'axes.titlelocation':'left'})
fig,(left,right)=plt.subplots(1,2,figsize=(8.15,3.05),layout='constrained')
styles=[(1.2,'#065d80'),(1.8,'#a94a27')]
for xi,colour in styles:
    for variant,ls in [('fiducial','-'),('reff','--')]:
        lp=values[f'xi{xi}_{variant}']; c=cumulative_trapezoid(np.exp(lp),strength,initial=0)
        fraction=strength/(2/radius(xi)(0.)[0]**2)
        left.plot(100*fraction,c/c[-1],color=colour,ls=ls,lw=1.8)
left.axhline(.95,linestyle=':',color='0.35',lw=1); left.text(.90,.953,'95%',color='0.3',va='bottom',ha='center',fontsize=8)
left.set(xlim=(0,1.0),ylim=(0,1.045),xlabel=r'Effective fraction of predicted static force, $100A/\alpha_0$ (%)',ylabel='Cumulative posterior probability',title='Galaxy warp likelihood')
left.legend(handles=[Line2D([],[],color='0.25',ls='-',label='Fiducial disk radii'),
                     Line2D([],[],color='0.25',ls='--',label='Alternative disk radii')],loc='lower right',frameon=False,fontsize=8)
z=np.linspace(0,3,200)
for xi,colour in styles:
    x=radius(xi); right.plot(z,100*np.abs(x(-np.log1p(z))[0]/x(0.)[0]-1),color=colour,lw=1.8,label=rf'$x_i={xi}$')
maxdrift=100*np.sqrt(WARP_ENVELOPE/2)*excursion(z)
right.fill_between(z,0,maxdrift,color='#dedede',lw=0);right.plot(z,maxdrift,color='0.30',lw=1.5,label='Local-envelope cap')
right.set(xlabel='Redshift',ylabel=r'Mass change $100|m_0/m(z)-1|$ (%)',xlim=(0,3.05),ylim=(0,51),title='Conditional mass-drift bound')
right.legend(loc='upper left',frameon=False,fontsize=8)
for ax in (left,right):
 ax.grid(axis='y',color='#e3e5e7',lw=.5);ax.set_axisbelow(True)
fig.savefig(out/'warp_figure.pdf',metadata={'CreationDate':None,'ModDate':None})
