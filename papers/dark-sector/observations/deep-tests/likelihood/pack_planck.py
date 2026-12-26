#!/usr/bin/env python3
"""Compact data without discarding any entry used by this Planck 2018 primary likelihood."""
import hashlib
import io
import json
from pathlib import Path
from zipfile import ZipFile
import numpy as np
from scipy.io import FortranFile


def main():
    base=Path(__file__).resolve().parent;raw=base/'data'
    expected=json.loads((base/'source_hashes.json').read_text())
    for filename,digest in expected.items():
        if hashlib.sha256((raw/filename).read_bytes()).hexdigest()!=digest:
            raise ValueError('Unexpected input digest: '+filename)
    out={};table=np.loadtxt(raw/'cl_cmb_plik_v22.dat');out['bin_ell']=table[:,0];out['data']=table[:,1]
    d=FortranFile(raw/'c_matrix_plik_v22.dat').read_reals().reshape(613,613);out['cov_lower']=d[np.tril_indices(613)]
    for key in ['blmin','blmax']:out[key]=np.loadtxt(raw/(key+'.dat')).astype(int)[:215]
    out['weights']=np.loadtxt(raw/'bweight.dat')[:2479]
    out['reference_Dl']=np.loadtxt(raw/'Dl_planck2015fit.dat')[:,1:]
    with ZipFile(raw/'planck_2018_lowT.zip') as z:
        for k in ['cl2x_1','cl2x_2','cov','mu','mu_sigma']:
            x=np.loadtxt(io.BytesIO(z.read(k+'.txt')))
            out[k]=x[:,:28] if k.startswith('cl2x') else(x[:28,:28] if k=='cov' else x[:28])
    with ZipFile(raw/'planck_2018_lowE.zip') as z:out['EE_prob']=np.loadtxt(io.BytesIO(z.read('prob_table.txt')))
    np.savez_compressed(base/'planck2018.npz',**out)


if __name__=='__main__':main()
