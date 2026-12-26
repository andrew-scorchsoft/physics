"""Transform original ACT DR6.02 cold-dark-matter isocurvature posterior chains.

Run in the data folder with Python 3 and NumPy. By default read compact_samples.npz.
To regenerate compact_samples.npz, use --from-archives, with any missing archives
downloaded from the collaboration's NERSC release. Each NPZ array contains original
retained rows, no rounding, restricted to the named columns; column weights are
the released weights and the first 10% of row indices have been removed per chain.
"""
import argparse
import hashlib
import io
import re
import tarfile
from math import gamma, pi
from pathlib import Path
from urllib.request import urlopen
import numpy as np

BASE = "https://portal.nersc.gov/project/act/dr6.02/chains/compressed/iso/"
ROOT = Path(__file__).resolve().parent
FILES = {
    "Planck_fixed": ("planck_iso+cdiuc1_class", "bad31bd383796d2973ac219989dff4123e9616f16bb9da704336ff6d2578a79e"),
    "P_ACT_LB_fixed": ("p-actbase-l-b_iso+cdiuc1_class", "8b712c3cc151ea58d5316bfba2fc6f236847a5d3855d35f257df3162407e5bf3"),
    "Planck_free": ("planck_iso+cdiucf+ekmax_class", "f46969ec881e11c44fdfea0cedff187ed11066d0a5482947bd349f6966c08b80"),
}
COLUMNS = ("weight", "P_RR_1", "P_RR_2", "P_II_1", "P_II_2", "omega_cdm")
PIVOTS = (0.002, 0.05, 0.1)  # inverse Mpc


def extract():
    out = {"columns": np.array(COLUMNS + ("chain",))}
    for short, (prefix, expected) in FILES.items():
        path = ROOT / (prefix + ".tar.gz")
        if not path.exists():
            with urlopen(BASE + path.name, timeout=120) as src, path.open("wb") as target:
                while chunk := src.read(2**20):
                    target.write(chunk)
        with path.open("rb") as f:
            if hashlib.file_digest(f,"sha256").hexdigest()!=expected:
                raise ValueError(f"Bad archive hash: {path}")
        parts = []
        with tarfile.open(path,"r|gz") as archive:
            for member in archive:
                m = re.search(r"\.(\d+)\.txt$", member.name)
                if not m:
                    continue
                stream = archive.extractfile(member)
                names = stream.readline().decode().lstrip("#").split()
                cols = [names.index(c) for c in COLUMNS]
                vals = np.loadtxt(io.BytesIO(stream.read()), usecols=cols)
                vals = vals[int(0.1*len(vals)):]
                parts.append((int(m[1]), np.c_[vals, np.full(len(vals),int(m[1]))]))
        out[short] = np.concatenate([v for _,v in sorted(parts)])
    np.savez_compressed(ROOT/"compact_samples.npz", **out)


def q(x,w,p):
    order=np.argsort(x)
    return x[order][np.searchsorted(np.cumsum(w[order]),w.sum()*p)]


def summarize(label,x):
    w,pr1,pr2,pi1,pi2,wcdm,chn=x.T
    u=np.log(0.05/0.002)/np.log(0.1/0.002)
    ps=pi1**(1-u)*pi2**u
    pr=pr1**(1-u)*pr2**u
    ratios=[pi1/pr1,ps/pr,pi2/pr2]
    beta=np.array([r/(1+r) for r in ratios])
    print(label,"retained",len(w),"chains",len(set(chn)),"weight",int(sum(w)))
    print("Pis095",*(f"{q(z,w,.95):.5g}" for z in [pi1,ps,pi2]))
    print("beta95",*(f"{q(z,w,.95):.5g}" for z in beta))
    print("q95 H*/(f*|theta|)",np.pi*np.sqrt(q(ps,w,.95)))
    print("omega_cdm sigma correlation to Piso",np.cov(wcdm,ps,aweights=w)[0,1]/(np.sqrt(np.cov(wcdm,ps,aweights=w).diagonal()).prod()))
    unique=np.array(sorted(set(chn)))
    print("between-chain beta95 min/max",*(f"{v:.6g}" for v in (min(q(beta[1][chn==j],w[chn==j],.95) for j in unique),max(q(beta[1][chn==j],w[chn==j],.95) for j in unique))))
    if label.endswith("fixed"):
        # With the released flat power prior, compare equal-width posterior
        # bins including the physical boundary. This is a descriptive check.
        for width in (0.05, 0.1, 0.2):
            units = ps * 1e10
            edges = np.arange(0,(int(units.max()/width)+2)*width,width)
            counts,_ = np.histogram(units, bins=edges, weights=w)
            print("null-adjacent bin / modal bin",width,counts[0]/counts.max())
        # Constant-radius, full-DM harmonic benchmark in the June paper reanalysis.
        # Exact relic normalization scales as omega_cdm, holding the radiation
        # density and neutrino recipe fixed across these primary-CMB chains.
        x0_over_m_sq=(3.240592462901863e16/2.435e18)**2
        r_induced=2*(ps/pr)*x0_over_m_sq*wcdm/(.265*.674**2)
        r95=q(r_induced,w,.95)
        print("induced r .50 .95",q(r_induced,w,.50), r95,
              "conditional f*/fosc lower 95 for external r=.001",np.sqrt(.001/r95))
        print("fixed radial tensor ceiling 95 by mass (1,3,10)e-20 eV",
              *(r95*np.sqrt(3/np.array([1.,3.,10.]))))
    if label.endswith("free"):
        n=1+np.log(pi2/pi1)/np.log(50.)
        print("unconditioned nII quantiles under 2 amplitude prior",*(q(n,w,z) for z in (.05,.5,.95)))
        # Descriptive posterior covariance, not evidence for a nonzero mode.
        print("beta95 on max of 2 endpoint fractions",q(beta[[0,2]].max(axis=0),w,.95))
        # Transform a flat prior in two endpoint powers to a flat prior in
        # pivot power and n within a finite bin of n. Omit the common ln(50).
        jacobian = ps*(PIVOTS[0]*PIVOTS[2]/PIVOTS[1]**2)**(n-1)
        for target in (1.0,1.5,2.0):
            s = (1-target)/2
            hankel = 2**s * gamma(1.5+s)/gamma(1.5)
            for width in (0.10,0.05,0.025):
                use = abs(n-target)<width
                weights = w[use]/jacobian[use]
                power = q(ps[use], weights,.95)
                ess = weights.sum()**2 / (weights@weights)
                print("tilt slice",target,"half-width",width,"rows",int(use.sum()),
                      "weight-only ESS",round(ess),"Piso95",power,"H/(f theta)",pi*np.sqrt(power)/hankel)
            # File-by-file variation as a separate stability check.
            values=[]
            for chain in np.unique(chn):
                use = (abs(n-target)<0.05) & (chn==chain)
                p = q(ps[use],w[use]/jacobian[use],.95)
                values.append(pi*np.sqrt(p)/hankel)
            print("file-wise bounds range",min(values),max(values))


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--from-archives",action="store_true")
    args=parser.parse_args()
    if args.from_archives:
        extract()
    with np.load(ROOT/"compact_samples.npz",allow_pickle=False) as d:
        for key in FILES:
            summarize(key,d[key])
