"""Plot the published CMB-lensing and RSD intervals against tracer velocity response."""
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from eg_pilot import Z_ACT, MODEL_NAMES, eg, measured_intervals, theory

root = Path(__file__).parent
q = np.linspace(0, 1, 250)
fig, axes = plt.subplots(1, 2, figsize=(7.35, 3.65), sharey=True)
for ax, (sample,z) in zip(axes,Z_ACT.items()):
    lo95,lo68,med,hi68,hi95=measured_intervals(sample)["Combined"]
    ax.axhspan(lo95,hi95,color="#edf0ed",label="Data, central 95%")
    ax.axhspan(lo68,hi68,color="#ccdacf",label="Data, central 68%")
    ax.axhline(med,color="#627767",lw=.8,label="Data, median")
    for name,colour,line,tag in zip(MODEL_NAMES, ["#303e4b","#ad4e16","#254f94"],
                                    [":","-","--"], [r"$\Lambda$CDM",r"$x_i=1.2$",r"$x_i=1.8$"]):
        ax.plot(q, eg(theory(name,z),q), color=colour, linestyle=line,
                linewidth=1.9, label=tag)
    ax.set(xlim=(0,1),ylim=(.13,.72),xlabel=r"Phase contribution to galaxy velocity, $q$",
           title=f"{sample.upper()}    $z={z:.3f}$")
    ax.set_xticks([0,.25,.5,.75,1])
    ax.spines[["top","right"]].set_visible(False)
axes[0].set_ylabel(r"Lensing-to-velocity statistic $E_G$")
handles, labels=axes[0].get_legend_handles_labels()
fig.legend(handles,labels,ncol=3,loc="lower center",frameon=False,
           bbox_to_anchor=(.5, -.01),fontsize=9)
fig.subplots_adjust(top=.90, bottom=.31, left=.09, right=.97,wspace=.14)
fig.savefig(root/"eg_tracer.pdf",bbox_inches="tight")
fig.savefig(root/"eg_tracer.png",dpi=185,bbox_inches="tight")
