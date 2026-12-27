"""Rebuild the figure with NumPy, SciPy and matplotlib."""
import matplotlib.pyplot as plt
import numpy as np
from scipy.special import entr
from scipy.optimize import brentq

def rate(p):
    return .5 - (entr(p) + entr(1-p)) / np.log(2)

pc = brentq(rate, .01, .4)
assert abs(pc-.1100278644)<1e-10
p = np.linspace(0,.5,1001)
fig, ax = plt.subplots(figsize=(7.0,2.55), layout='constrained')
navy,teal,rust = '#173348','#006B6B','#B34324'
ax.plot(100*p, p*0+.5, color=navy, linewidth=2)
ax.axvline(pc*100, color=rust, linestyle=':')
ax.plot(100*p, np.maximum(rate(p),0), color=teal, linewidth=2.5)
ax.fill_between(100*p,np.maximum(rate(p),0),color=teal,alpha=.12)
ax.text(49,.46,'One shared flip decision',ha='right',color=navy,va='top',weight='bold')
ax.text(49,.035,'Independent flips',ha='right',color=teal,weight='bold')
ax.text(12,.23,'11.003% crossover',color=rust,weight='bold')
ax.set(xlim=(0,50),ylim=(-.025,.535),xlabel='Chance of a phase flip on each pair (%)',ylabel='Limiting bits per pair')
ax.spines[['right','top']].set_visible(False)
ax.tick_params(length=0,colors=navy)
ax.grid(axis='y',alpha=.16)
ax.set_axisbelow(True)
fig.savefig('rates.pdf',metadata={'CreationDate':None})
