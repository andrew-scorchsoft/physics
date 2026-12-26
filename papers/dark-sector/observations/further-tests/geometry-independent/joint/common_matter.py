#!/usr/bin/env python3
"""Restricted polar distance branch with one common late-time matter abundance."""
from pathlib import Path
import argparse
import csv
import sys
from urllib.request import urlopen
import hashlib

import numpy as np
from scipy.optimize import minimize_scalar
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
from branch_bao import GaussianBAO
from supernova import HubbleDiagram, INPUTS, BASE

def minimum(fun):
    grid=np.linspace(.05,.80,31)
    values=np.array([fun(x) for x in grid])
    c=[grid[0],grid[-1]]
    for i in range(1,len(grid)-1):
        if values[i]<=min(values[i-1],values[i+1]):
            c.append(minimize_scalar(fun,bounds=(grid[i-1],grid[i+1]),method="bounded",
                                     options={"xatol":2e-9}).x)
    return min(c,key=fun)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--sn-data",type=Path,default=HERE/"data"/"pantheon")
    p.add_argument("--download",action="store_true")
    args=p.parse_args()
    args.sn_data.mkdir(parents=True,exist_ok=True)
    for f,(url,sha) in INPUTS.items():
        path=args.sn_data/f
        if args.download and not path.exists():
            path.write_bytes(urlopen(BASE+url,timeout=90).read())
        if hashlib.sha256(path.read_bytes()).hexdigest()!=sha: raise ValueError(f"hash mismatch {path}")
    for fname, expected in {"mean.txt":"9ac154ab583ce759c0f7eef3c978c7c70a6ead2d18774caceadf1a350a640585",
                            "cov.txt":"252a143274c8a07c78694c119617d36594f6d7965d00319ca611c6ffb886e509"}.items():
        if hashlib.sha256((HERE/"data"/"bao"/fname).read_bytes()).hexdigest()!=expected:
            raise ValueError("Unexpected BAO input hash")
    table=np.genfromtxt(args.sn_data/"sn.dat",names=True,dtype=None,encoding="utf8")
    cv=np.loadtxt(args.sn_data/"cov.dat",skiprows=1).reshape(len(table),len(table))
    sn=HubbleDiagram(table,.5*(cv+cv.T),table['zHD']>.01)
    training=np.genfromtxt(HERE.parent/"desi_training.csv",delimiter=',',names=True)
    rows=[]
    sn_min=[sn.profile(r['eta'])[1] for r in training]
    for name,omit in [('full',None),('omit_LyA',2.33)]:
        bao=GaussianBAO(HERE/'data'/'bao',omit)
        minima=[]
        for k,r in enumerate(training):
            eta=r['eta']
            bao_f=lambda m:bao.fit_at(m,.05,eta)[0]
            total=lambda m:bao_f(m)+sn.fit(m,eta)[0]
            joint_om=minimum(total)
            bao_score,scale=bao.fit_at(joint_om,.05,eta)
            sn_score,intercept=sn.fit(joint_om,eta)
            b_min=bao_f(minimum(bao_f))
            total_chi=sn_score+bao_score
            check = bao.fit_at(joint_om,.05,eta,independent=True)[0] + sn.fit(joint_om,eta,independent=True)[0]
            if abs(check-total_chi)>1e-6 or total_chi > min(total(joint_om-1e-5),total(joint_om+1e-5))+1e-9:
                raise RuntimeError("Independent integration or local-profile minimum check failed")
            compatibility=total_chi-sn_min[k]-b_min
            minima.append((total_chi,b_min,compatibility))
            rows.append([name,eta,r['chi0_Mpl'],joint_om,scale,intercept,bao_score,sn_score,total_chi,
                         total_chi-minima[0][0],b_min-minima[0][1],sn_min[k]-sn_min[0],
                         compatibility,compatibility-minima[0][2]])
    with (HERE/'joint-results.csv').open('w') as f:
        out=csv.writer(f,lineterminator='\n')
        out.writerow(['selection','eta','chi0_over_M','omega_m_shared','BAO_calibration','SN_intercept','chi2_BAO_at_joint',
                      'chi2_SN_at_joint','chi2_joint','delta_joint','delta_BAO_separate','delta_SN_separate',
                      'compatibility_cost','change_in_compatibility_vs_LCDM'])
        out.writerows(rows)

if __name__=='__main__':main()
