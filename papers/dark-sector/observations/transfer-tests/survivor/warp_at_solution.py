#!/usr/bin/env python3
"""Evaluate the fixed survivor strength against the 8 Mpc local forward model in preceding bundle."""
from pathlib import Path
import argparse, hashlib, importlib.util, json
import numpy as np
from scipy.special import logsumexp
from survivor import values, trajectory, START, FINISH, X0

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("prior_bundle",type=Path,help="Directory containing warp_refit.py and warp_measurements.npz from previous public release")
    args=p.parse_args()
    src=args.prior_bundle/'warp_refit.py'; sample=args.prior_bundle/'warp_measurements.npz'
    spec=importlib.util.spec_from_file_location('static_warp',src)
    static=importlib.util.module_from_spec(spec);spec.loader.exec_module(static)
    with np.load(sample) as a: data=dict(a)
    n=-np.log1p(data['redshift'])
    assert n.min()>=START and n.max()<=FINISH
    s=trajectory(START,FINISH); az=values(n,s(n))['alpha']
    stats={"fixed_alpha0":2/X0**2,"shape_min_over_today":float(min(az)*X0*X0/2),
           "shape_max_over_today":float(max(az)*X0*X0/2),"galaxies":len(n),
           "data_sha256":hashlib.sha256(sample.read_bytes()).hexdigest(),"likelihood_source_sha256":hashlib.sha256(src.read_bytes()).hexdigest()}
    null=static.loglike_at_signal(data,np.zeros(len(n)))
    for order in [3,5,7]:
        nodes,w=static.rule(data,order)
        null_val=logsumexp([null(p)+c for p,c in zip(nodes,w)])
        vals={}
        for label,scale in [('fiducial',1.),('alternative_radius',data['reff'])]:
            f=static.loglike_at_signal(data,az*scale)
            vals[label]=float(-2*(logsumexp([f(p)+c for p,c in zip(nodes,w)])-null_val))
        stats['delta_minus2ln_marginal_likelihood_nuisance_order_'+str(order)]=vals
    output=Path(__file__).resolve().parent/'warp-at-solution.json'
    output.write_text(json.dumps(stats,indent=2)+'\n')
    print(output.read_text())
if __name__=='__main__':main()
