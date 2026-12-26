"""Render the simulated pair kernel and the independent experimental witness."""
from pathlib import Path
import csv
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

base = Path(__file__).resolve().parent
with (base / "pair_response.csv").open() as f:
    rows = list(csv.DictReader(f))
with (base / "chou_matrix_entries.csv").open() as f:
    reconstructions = list(csv.DictReader(f))
plt.rcParams.update({"font.size": 8.5, "axes.spines.top": False,
                     "axes.spines.right": False, "pdf.fonttype": 42})
fig, (a,b) = plt.subplots(1,2,figsize=(7.1,2.9), layout="constrained")
t=np.array([float(row["t_us"]) for row in rows])
use=t<=2.5
for key,label,color,style in (
    ("pure",r"Entangled $v=1$", "#087a76", "-"),
    ("half",r"$v=1/2$ and separable mimic", "#67459a", "--"),
    ("dephased","Dephased mixture", "#797979", ":"),
):
    values=np.array([float(row[key]) for row in rows])
    a.plot(t[use],values[use],style,lw=1.55,color=color,label=label)
a.set(xlabel=r"Time ($\mu$s)",ylabel=r"Pair response $\hbar\chi_{AB}^{QQ}$",xlim=(0,2.5))
a.set_title("a   Simulated retarded response",loc="left",fontsize=9.5)
a.legend(fontsize=7,frameon=False,loc="lower left",bbox_to_anchor=(0,-.02),labelspacing=.2)
for y,row in enumerate(reconstructions):
    c=float(row["abs_c"]); limit=np.sqrt(float(row["P00"])*float(row["PNN"]))
    b.plot([limit,c],[y,y],color="#aaaaaa",lw=1.5)
    b.scatter([limit],[y],color="#555555",marker="|",s=180,linewidths=2,
              label="Separable ceiling" if y==0 else None)
    b.scatter([c],[y],color="#087a76",s=32,label="Tomographic magnitude" if y==0 else None)
    b.annotate(f"{c:.3f}",(c,y),xytext=(0,9),textcoords="offset points",ha="center")
    b.annotate(f"{limit:.3f}",(limit,y),xytext=(0,9),textcoords="offset points",ha="center")
b.set(xlim=(-.035,.43),ylim=(-.62,1.52),yticks=[0,1],yticklabels=["1 phonon","2 phonons"],
      xlabel=r"Coherence magnitude $|\rho_{N0,0N}|$")
b.set_title("b   Mechanical-resonator tomography",loc="left",fontsize=9.5)
b.legend(fontsize=7,frameon=False,loc="lower center",ncol=2,handletextpad=.12,columnspacing=.6)
fig.savefig(base/"response-witness.pdf")
