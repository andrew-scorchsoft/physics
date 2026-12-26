#!/usr/bin/env python3
"""Draw the restricted-branch likelihood and held-out high-redshift prediction.

Run from any directory after generating both dense profile CSVs in results/:
python plot_branch_bao.py /path/to/data branch_bao.pdf
"""
import argparse
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator
import numpy as np

from branch_bao import GaussianBAO, background


def read_profile(filename):
    with (Path(__file__).resolve().parent / "results" / filename).open() as source:
        return [{k: float(v) for k,v in row.items()}
                for row in csv.DictReader(source) if float(row["eta"]) <= 1/3 + 1e-8]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("data_dir",type=Path)
    parser.add_argument("output",type=Path)
    options = parser.parse_args()
    all_z = read_profile("profile_dense.csv")
    held_out = read_profile("profile_dense_no_lya.csv")
    full=GaussianBAO(options.data_dir)
    index=np.flatnonzero(np.isclose(full.z,2.33)&(full.labels=="DH_over_rs")).item()
    observed, sigma = full.means[index], np.linalg.norm(full.chol[index,:])
    z = np.array([2.33])
    predicted = []
    for row in held_out:
        _, h, _, _ = background(z, row["Omega_m0"],0.05,row["eta"])
        predicted.append(row["c_over_H0_rd"]/h[0])

    plt.rcParams.update({"font.family":"DejaVu Sans","font.size":9,
                         "axes.spines.top":False,"axes.spines.right":False})
    fig, (left,right)=plt.subplots(1,2,figsize=(7.35,2.85),layout="constrained")
    col,alt="#17446a","#aa5a18"
    for dataset, color, label in ((all_z,col,"All seven redshifts"),
                                  (held_out,alt,"Omit $z=2.33$")):
        left.plot([r["eta"] for r in dataset],[r["delta_chi2"] for r in dataset],
                  color=color,lw=2,label=label)
    left.set_ylabel(r"Profile $\Delta\chi^2$ vs flat $\Lambda$CDM")
    left.legend(frameon=False,loc="upper left",fontsize=8)
    left.set_title("A   BAO fit",loc="left",fontweight="bold")
    right.axhspan(observed-sigma,observed+sigma,color="#c5dae2",alpha=.8,
                  label=r"DESI marginal $1\sigma$")
    right.axhline(observed,color=col,linewidth=.8)
    right.plot([r["eta"] for r in held_out],predicted,lw=2,color=alt,
               label=r"Fit to $z\leq1.484$")
    right.set_ylabel(r"$D_H(2.33)/r_d$")
    right.set_title("B   Held-out radial distance",loc="left",fontweight="bold")
    right.legend(frameon=False,loc="lower left",fontsize=8)
    for ax in (left,right):
        ax.set(xlabel=r"Inverse present radius $M_{\rm Pl}/\chi_0$",xlim=(0,1/3))
        ax.set_xticks((0,.1,.2,.3))
        ax.yaxis.set_major_locator(MaxNLocator(5))
        ax.grid(axis="y",alpha=.18)
    fig.savefig(options.output,bbox_inches="tight")
    plt.close(fig)


if __name__=="__main__":
    main()
