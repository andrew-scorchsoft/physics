"""Fit the laboratory source's published Fig. 3 point tables without using its fit curves."""
import hashlib
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
HASHES = {"Fig3b_E.txt":"2213944af1f64ab749e62a4cbe8bc13b",
          "Fig3b_E_uncorrelated.txt":"c299f96d64e7c2ee9dd82b7968afd606",
          "Fig3c_C.txt":"5e3eaedd9b6f346a69bc9ef8dcc88805"}


def read(name):
    data = (HERE/name).read_bytes()
    if hashlib.md5(data).hexdigest() != HASHES[name]:
        raise ValueError(f"Unexpected content for {name}")
    return np.loadtxt(HERE/name, delimiter=",", unpack=True)


def fit(name):
    phi, score = read(name)
    design = np.stack([np.cos(phi),np.sin(phi)],axis=1)
    beta,*_ = np.linalg.lstsq(design,score,rcond=None)
    return {"points":len(phi),"unweighted_harmonic_amplitude":float(np.linalg.norm(beta)),
            "rms_residual":float(np.mean((score-design@beta)**2)**.5)}


if __name__ == "__main__":
    phi,c = read("Fig3c_C.txt")
    out={"source_doi":"10.5281/zenodo.17939482", "paired":fit("Fig3b_E.txt"),
         "uncorrelated":fit("Fig3b_E_uncorrelated.txt"),"largest_tabulated_C":float(max(c)),
         "phase_at_largest_C":float(phi[np.argmax(c)])}
    value=json.dumps(out,indent=2)+"\n"
    print(value,end="")
    (HERE/"helium-results.json").write_text(value)
