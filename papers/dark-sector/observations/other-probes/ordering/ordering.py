"""Refit measured sideband spectra and construct a classical readout control.

Requires numpy and scipy. The input is the authors' unmodified fig2abc.zip.
"""
import argparse
import csv
import hashlib
from collections import defaultdict
from pathlib import Path
import zipfile

import numpy as np
from scipy.optimize import least_squares
from scipy.stats import chi2


DATA_SHA256 = "68e287d5a1007945e3b81121722309ff0852496c20b07a3811638a6f75ed932f"
DETUNINGS_MHZ = (.83, .93, 1.03, 1.13)


def model(parameters, bands, separate_widths):
    """Local baseline, centre, and height per sideband, with HWHM in kHz."""
    hwhm = parameters[6:8] if separate_widths else [parameters[6]] * 2
    profiles = []
    for band, (freq, _) in enumerate(bands):
        baseline, height, centre = parameters[3*band:3*band+3]
        profiles.append(baseline+height/(1+((freq-centre)/hwhm[band])**2))
    return profiles


def derived(parameters, separate_widths):
    stokes, anti = parameters[1], parameters[4]
    ratio = anti/stokes
    if separate_widths:
        ratio *= parameters[7]/parameters[6]
    return ratio


def fit_pair(bands, separate_widths=False, halfwindow=25., hac_lag=12):
    bands = [(f[abs(f)<halfwindow],s[abs(f)<halfwindow]) for f,s in bands]
    inputs = []
    for f,s in bands:
        central = abs(f)<5.
        inputs.extend((1.,max(s[central])-1.,0.))
    nw = 2 if separate_widths else 1
    inputs += [1.] * nw
    lower = [.8,0,-8]*2+[.04]*nw
    upper = [1.2,5,8]*2+[15]*nw
    def residual(par):
        return np.concatenate([est-s for est,(_,s) in zip(model(par,bands,separate_widths),bands)])
    solution = least_squares(residual, inputs, bounds=(lower,upper),ftol=1e-12,gtol=1e-12,xtol=1e-12)
    assert solution.success
    # Heteroskedasticity/autocorrelation-consistent sandwich, within sidebands.
    # Frequency-binned averages only. Cross-sideband joint acquisition is unavailable.
    par = solution.x
    jac = solution.jac
    scores = jac*solution.fun[:,None]
    meat = scores.T@scores
    start = 0
    for f,_ in bands:
        local = scores[start:start+len(f)]
        for lag in range(1,hac_lag+1):
            cross = local[:-lag].T@local[lag:]
            meat += (1-lag/(hac_lag+1))*(cross+cross.T)
        start += len(f)
    bread = np.linalg.inv(jac.T@jac)
    covariance = bread@meat@bread
    ratio = derived(par,separate_widths)
    gradient = np.zeros(len(par))
    gradient[1] = -ratio/par[1]
    gradient[4] = ratio/par[4]
    if separate_widths:
        gradient[6] = -ratio/par[6]
        gradient[7] = ratio/par[7]
    se = np.sqrt(gradient@covariance@gradient)
    return par,ratio,se,covariance


def mimic(positive_height,negative_height):
    """Two realisable classical readout envelopes share a causal driven coordinate."""
    lam = (positive_height-negative_height)/4
    force_power = (positive_height+negative_height)/2-2*lam**2
    assert force_power>=0
    # y_1=xi_1 + H*(F + lam*(xi_1-xi_2)), y_2 with xi_2 direct.
    H = 1/(1-1j*np.linspace(-20,20,101))
    cross_err = 0.
    for i,height in enumerate((positive_height,negative_height)):
        unit = np.eye(2)[i]
        t = unit[:,None]+np.array([lam,-lam])[:,None]*H
        observed = np.sum(abs(t)**2,axis=0)+force_power*abs(H)**2
        target = 1+height*abs(H)**2
        cross_err = max(cross_err,max(abs(observed-target)))
    return lam,force_power,cross_err


def density_commutator(occupations, q):
    """Integrated signed line weights; wavevectors in k, energies in E_R."""
    momenta = set(occupations)
    momenta.update((px-q[0],py-q[1]) for px,py in occupations)
    lines = defaultdict(float)
    for px,py in momenta:
        final = (px+q[0],py+q[1])
        gap = final[0]**2+final[1]**2-px**2-py**2
        lines[gap] += occupations.get((px,py),0.)-occupations.get(final,0.)
    return dict(sorted(lines.items()))


def run(archive):
    if hashlib.sha256(archive.read_bytes()).hexdigest()!=DATA_SHA256:
        raise ValueError("unrecognised archive; compare SHA-256 with the source manifest")
    with zipfile.ZipFile(archive) as z:
        arr = np.loadtxt(z.open("data2b.csv"), delimiter=",")
        f2c,n2c,e2c = np.loadtxt(z.open("data2c.csv"), delimiter=",")
    assert arr.shape==(16,720)
    rows = []
    for i,detuning in enumerate(DETUNINGS_MHZ):
        bands = [(1000*arr[4*i+j],arr[4*i+j+1]) for j in (0,2)]
        par,ratio,se,covariance = fit_pair(bands)
        lam,force,err = mimic(par[1],par[4])
        assert err<2e-14
        variations = [fit_pair(bands,separate_widths=False,halfwindow=w)[1] for w in (15,20,30)]
        free,free_ratio,free_se,free_covariance = fit_pair(bands,separate_widths=True)
        free_area_difference = (free[1]*free[6]-free[4]*free[7])/4
        free_gradient = np.array([0,free[6],0,0,-free[7],0,free[1],-free[4]])/4
        free_area_se = np.sqrt(free_gradient@free_covariance@free_gradient)
        _,_,se24,_ = fit_pair(bands,hac_lag=24)
        j = i+1  # Figure 2b displays nominal 0.8, 0.9, 1.0, 1.1 MHz.
        assert abs(f2c[j]-detuning*1000)<1e-10
        gamma = par[6]
        difference = par[1]-par[4]
        gradient = np.array([0.,gamma,0.,0.,-gamma,0.,difference])/4
        physical_lam_se = np.sqrt(gradient@covariance@gradient)
        rows.append(dict(detuning_MHz=detuning,stokes_height=par[1],anti_height=par[4],
                         common_HWHM_kHz=par[6],ratio=ratio,ratio_se_HAC12=se,
                         ratio_se_HAC24=se24,occupation=ratio/(1-ratio),
                         author_occupation=n2c[j],author_occupation_err=e2c[j],
                         ratio_window15=variations[0],ratio_window20=variations[1],
                         ratio_window30=variations[2],ratio_freewidth=free_ratio,
                         ratio_freewidth_se=free_se,mimic_lambda=lam,mimic_force_psd=force,
                         mimic_lambda_kHz=lam*gamma,mimic_lambda_kHz_se=physical_lam_se,
                         free_area_over_4pi_kHz=free_area_difference,free_area_over_4pi_kHz_se=free_area_se,
                         mimic_max_spectral_error=err))
    return rows


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive",type=Path)
    parser.add_argument("--csv",type=Path)
    args = parser.parse_args()
    rows = run(args.archive)
    for row in rows:
        print(" ".join(f"{k}={v:.5g}" for k,v in row.items()))
    if args.csv:
        with args.csv.open("w",newline="") as stream:
            writer = csv.DictWriter(stream,fieldnames=list(rows[0]),lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)
    for quantity in ("mimic_lambda_kHz","free_area_over_4pi_kHz"):
        values = np.array([row[quantity] for row in rows])
        errors = np.array([row[quantity+"_se"] for row in rows])
        common = np.average(values,weights=1/errors**2)
        chi_square = np.sum(((values-common)/errors)**2)
        print(quantity,"common value, conditional SE, chi-square (3 dof), p:",
              common,1/np.sqrt(sum(1/errors**2)),chi_square,chi2.sf(chi_square,3))
    # Four-mode density recoil. The line is 4 E_R=2 m v^2.
    matched_occupations = {(1,0):.5,(-1,0):.5,(0,1):.5,(0,-1):.5}
    for q in ((1,1),(-1,1)):
        lines = density_commutator(matched_occupations,q)
        assert lines=={-4:-1.,0:0.,4:1.}
        print("four-mode reciprocal odd spectrum",q,lines)
    frequency = 2*3e-20*1e-6 / 4.135667696e-15
    print("recoil frequency Hz; period yr",frequency,1/frequency/(365.25*86400))
