#!/usr/bin/env python3
"""Fixed, DESI-trained present-rest polar histories against Moresco chronometer H(z)."""
from pathlib import Path
import csv
import hashlib
import json
import numpy as np
from scipy.linalg import cholesky, solve_triangular, cho_solve
from branch_bao import background

HERE = Path(__file__).resolve().parent
HASH = {"HzTable_MM_BC03.dat": "32ce92caf251cb60a7a837c71f1856bea2b44fa5c1041f85410d11cb8164da98",
        "data_MM20.dat": "577ac2f346e346fe7cf94daa7b7000c05d04ebc8a029cda31e0d8643b956a485"}
FIVE = 2


def data():
    for filename, expected in HASH.items():
        if hashlib.sha256((HERE/"data"/filename).read_bytes()).hexdigest() != expected:
            raise ValueError(f"File hash differs for {filename}")
    z,h,sd = np.loadtxt(HERE/"data"/"HzTable_MM_BC03.dat",delimiter=",",usecols=(0,1,2),unpack=True)
    zm,imf,library,sps_all,sps_odd = np.loadtxt(HERE/"data"/"data_MM20.dat",unpack=True)
    def systematic(percent):
        effect = h*np.interp(z,zm,percent)/100
        return np.outer(effect,effect)
    diag = np.diag(sd**2)
    working = diag + systematic(imf) + systematic(sps_odd)
    # Release notebook deliberately excludes the explicit stellar-library term; here it is a sensitivity only.
    return z,h,{"notebook":working,"quoted_diagonal":diag,"diagonal_of_notebook":np.diag(np.diag(working)),
                "all_SPS_instead":diag+systematic(imf)+systematic(sps_all)}


def whitened(cc,h,shapes):
    L = cholesky(cc,lower=True)
    return solve_triangular(L,h,lower=True), solve_triangular(L,shapes.T,lower=True).T


def fit(y,t):
    precision = t@t
    h0 = (t@y)/precision
    if h0<=0:
        raise ValueError("Unphysical H0")
    r = y - h0*t
    return float(h0), float(precision**-.5), float(r@r)


def conditional(h,cc,shape,keep):
    lower = cc[np.ix_(keep,keep)]
    upper = cc[np.ix_(~keep,~keep)]
    cross = cc[np.ix_(keep,~keep)]
    L = cholesky(lower,lower=True)
    transfer = cho_solve((L,True),cross).T
    yl,tl = whitened(lower,h[keep],np.array([shape[keep]]))
    h0,err,_ = fit(yl,tl[0])
    v = shape[~keep] - transfer @ shape[keep]
    mat = upper - transfer @ cross + np.outer(v,v)*err**2
    mean = transfer@h[keep] + h0*v
    LH = cholesky(mat,lower=True)
    resid = solve_triangular(LH,h[~keep]-mean,lower=True)
    logdet = 2*np.log(np.diag(LH)).sum()
    return float(resid@resid + logdet)


def main():
    z,h,covs = data()
    before = np.genfromtxt(HERE/"desi_training.csv",delimiter=",",names=True)
    templates = np.array([background(z,r["Omega_m0"],.05,r["eta"])[1] for r in before])
    independent = np.array([background(z,r["Omega_m0"],.05,r["eta"],True)[1] for r in before])
    if np.max(abs(templates-independent))>1e-7:
        raise RuntimeError("Independent background integration disagrees")
    details = {"z":z.tolist(),"n":len(z),"checks":{},"source_input_hashes":HASH}
    rows=[]
    for name,cc in covs.items():
        for label,keep in [("all",z>0),("up_to_1",z<=1),("within_systematics_grid",z<=1.475)]:
            y,t=whitened(cc[np.ix_(keep,keep)],h[keep],templates[:,keep])
            base_h0,_,base_chi=fit(y,t[0])
            for k,r in enumerate(before):
                h0,err,chi=fit(y,t[k])
                rows.append([name,label,len(y),r["chi0_Mpl"],r["Omega_m0"],h0,err,chi,chi-base_chi])
            # Increment for the directional test of the one pre-existing five-radius history.
            direction=t[FIVE] - t[0] * ((t[FIVE]@t[0])/(t[0]@t[0]))
            norm=np.linalg.norm(direction)
            zz=y@direction/norm
            if abs(t[0]@direction)>1e-9:
                raise ArithmeticError("Scale projection failed")
            details["checks"][name+"_"+label]={"reference_profile_H0":base_h0,
                  "five_radius_signed_z_against_reference":float(zz),
                  "expected_shift_if_five_radius_at_its_own_fitted_H0":float(fit(y,t[FIVE])[0]*norm),
                  "profiled_chi2_reference":base_chi, "profiled_chi2_five":fit(y,t[FIVE])[2]}
        score = np.array([conditional(h,cc,templates[i],z<=1) for i in (0,FIVE)])
        details["checks"][name+"_heldout_z_above_1"]={"conditional_predictive_delta_minus2logp":float(score[1]-score[0])}
        # Gaussian flat-H0 evidence factor is 1/sqrt(sum(t^2)); for two models the
        # high-block predictive = all minus low, including corresponding precision terms.
        terms=[]
        for mask in (z>0,z<=1):
            y,t=whitened(cc[np.ix_(mask,mask)],h[mask],templates[:,mask])
            terms.append(float(fit(y,t[FIVE])[2]-fit(y,t[0])[2]+np.log((t[FIVE]@t[FIVE])/(t[0]@t[0]))))
        if abs((terms[0]-terms[1]) - (score[1]-score[0]))>1e-8:
            raise ArithmeticError("Conditional predictive cross-check failed")
    with (HERE/"chronometers-results.csv").open("w") as f:
        out=csv.writer(f,lineterminator="\n")
        out.writerow(["covariance","selection","n","chi0_M","DESI_omega_m","H0_profile","H0_error_given_shape","chi2","delta_chi2"])
        out.writerows(rows)
    (HERE/"chronometers-checks.json").write_text(json.dumps(details,indent=2)+"\n")


if __name__=="__main__":
    main()
