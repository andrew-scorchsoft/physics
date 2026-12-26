"""Plot the n=2 theorem and the two source preparations with identical S."""
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
root=Path(__file__).parent
from density_frontier import frontier
plt.rcParams.update({'font.family':'DejaVu Sans','pdf.fonttype':42})
fig,ax=plt.subplots(figsize=(8,4.7),layout="constrained")
z=np.linspace(0,2,1001); boundary=np.array([frontier(2,x) for x in z])
ax.fill_between(z,0,1,color="#eceff1")
ax.fill_between(z,1,boundary,color="#bce2d7")
ax.plot(z,boundary,color="#00675c",lw=2.6)
ax.plot([0],[1],"o",ms=8,color="#9f3b26",clip_on=False)
ax.plot([1],[1],marker="s",ms=7,color="#26386a")
ax.text(.02,1.04,"Entangled pair",color="#8b3120",fontsize=10)
ax.annotate("Separable squeezed product",(1,1),xytext=(1.08,1.13),ha="left",
            arrowprops=dict(arrowstyle="-",lw=.8,color="#26386a"),color="#26386a",fontsize=10)
ax.text(.025,1.20,"Negative partial\ntranspose",color="#005045",fontsize=10)
ax.text(1.07,1.55,"Witness inconclusive",color="#344249",fontsize=11)
ax.text(.27,.85,"Below the four-mode quantum recoil floor",color="#4a535c",fontsize=10)
ax.set(xlim=(-.015,2),ylim=(.78,2.05),xlabel="Upper bound on cross-group occupation, U",
       ylabel="Mean diagonal density power",title="Separable boundary at mean particle count 2")
ax.spines[["top","right"]].set_visible(False)
ax.set_xticks([0,.25,.5,.75,1,1.25,1.5,1.75,2])
ax.set_yticks([.8,1,1.2,1.4,1.6,1.8,2])
fig.savefig(root/"density_frontier_plot.pdf")
