"""Compare the two example histories with the conditional warp-template envelope."""
from pathlib import Path
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'local-gravity'))
from drift_limit import excursion, radius, WARP_ENVELOPE

z=np.linspace(0,3,200)
fig,ax=plt.subplots(figsize=(6.4,2.35),layout="constrained")
limit=100*np.sqrt(WARP_ENVELOPE/2)*excursion(z)
ax.fill_between(z,0,limit,color="#c8dfdb",label="Conditional upper envelope")
for x,colour in [(1.2,"#21536c"),(1.8,"#a0532e")]:
    curve=radius(x)
    ax.plot(z,100*abs(1-curve(-np.log1p(z))[0]/curve(0)[0]),label=rf"v10, initial $\chi/M_{{\rm Pl}}={x:.1f}$",c=colour)
ax.set(xlim=(0,3),ylim=(0,55),xlabel="Redshift",ylabel="Mass change (%)")
ax.spines[['top','right']].set_visible(False)
ax.legend(frameon=False,loc="upper left",fontsize=8);ax.grid(axis="y",alpha=.18)
fig.savefig(here/'mass-history.pdf',bbox_inches='tight')
