#!/usr/bin/env python3
"""Extract the fiducial 8 Mpc inputs of Desmond & Ferreira (2026) from their public record."""
import argparse
import hashlib
import io
import json
import re
from pathlib import Path
import tarfile

import numpy as np


EXPECTED = {"catalogue": "3a8f8334a804ac0f9cf08d0443ba34b0abf39df53ec50c8a07b11c01f06df2ce",
            "signals": "056fbb128efade3b2ed0029777a619f3880b8afa51a09fa7fbadc0206bc46885",
            "measurement": "dcd84543675b85a4b86407d0e8005dcff70568290a96b4ac4c7baedd7b06d1f4",
            "inference": "e9a8514386db30757e68b957553bd735908be2b26b5fca43c98ebb70efba3510",
            "results": "e43e0851a99cb29b540c5194f8c1d328e90ce3ffe10eaa21db975100a2d40a21"}


def record(root,part,name):
    file=root/f"dfw_{part}.tar.gz"
    if hashlib.sha256(file.read_bytes()).hexdigest()!=EXPECTED[part]:
        raise ValueError(f"{part} release hash mismatch")
    with tarfile.open(file) as handle:
        return handle.extractfile(name).read()


def catalogue_redshift(root):
    """Read the scalar Z column from this checksum-locked NSA FITS binary table."""
    data=record(root,"catalogue","catalogue/warp_match.fits")
    start=data.index(b"XTENSION= ")
    end=next(i for i in range(start,len(data),80) if data[i:i+8]==b"END     ")
    header={data[i:i+8].decode().strip():data[i+10:i+80].decode().split("/")[0].strip(" '")
            for i in range(start,end,80) if data[i+8:i+10]==b"= "}
    width,rows=int(header["NAXIS1"]),int(header["NAXIS2"])
    offset=0
    for i in range(1,int(header["TFIELDS"])+1):
        number,fmt=re.fullmatch(r"(\d*)([A-Z])",header[f"TFORM{i}"]).groups()
        if header[f"TTYPE{i}"]=="Z":
            if fmt!="E" or number not in ("","1"):
                raise ValueError("redshift column format changed")
            table=(end+80+2879)//2880*2880
            return np.ndarray((rows,),dtype=">f4",buffer=data,offset=table+offset,strides=(width,)).astype(float)
        offset+=int(number or 1)*{"A":1,"B":1,"I":2,"J":4,"E":4,"D":8}[fmt]
    raise ValueError("missing NSA redshift")

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive_dir",type=Path)
    parser.add_argument("output_dir",type=Path)
    args=parser.parse_args()
    root,out=args.archive_dir,args.output_dir
    out.mkdir(exist_ok=True,parents=True)
    S=np.genfromtxt(io.BytesIO(record(root,"signals","signals/Signals_warp_NoScreen_19.dat")))
    with np.load(io.BytesIO(record(root,"measurement","measurement/new_w1.npz"))) as N:
        w=N["w1_mf_r"]; e=N["w1_mf_err_r"]; scale=N["S2_mf_fid"]
        z=catalogue_redshift(root)[N["warp_match_row"]]
        keep=N["ok_r"] & (N["npix_med_r"]>=3) & np.isfinite(w) & np.isfinite(scale) & N["size_ok"]
        keep[[6,1222,1875,3036,4163,4208,4318]]=False
        if not np.all(scale[keep]>0):
            raise ValueError("invalid fiducial scale")
        if keep.sum()!=3968:
            raise ValueError("selection differs from published analysis")
        valid=np.arange(15)[None,:]<S[:,2,None]
        W=np.where(valid,S[:,3:18],0.)[keep]
        M=np.where(valid,S[:,18:33],0.)[keep]*scale[keep,None]
        C=np.where(valid,S[:,33:48],0.)[keep]*scale[keep,None]**2
        idrow,col=np.nonzero(W>0)
        np.savez_compressed(out/"warp_measurements.npz", w=w[keep],error=np.nan_to_num(e[keep]),
                            distance=S[keep,1], redshift=z[keep],
                            signal_index=np.flatnonzero(keep), size_factor=scale[keep],
                            reff=N["S2_mf_reff"][keep]/scale[keep], row=idrow, weight=W[idrow,col],
                            mean=M[idrow,col], variance=C[idrow,col])
    published=json.loads(record(root,"inference","inference/t/sgpub19_fid.json"))
    results=json.loads(record(root,"results","results/summary_sg.json"))
    (out/"warp_reference.json").write_text(json.dumps({"8Mpc_fiducial":published,
                  "8Mpc_reff":json.loads(record(root,"inference","inference/t/sgpub19_reff.json")),
                  "headline":results["headline"],"mc_floor":results["mc_floor"]},indent=2)+"\n")
    print(len(w[keep]),len(idrow),float(S[keep,1].min()),float(S[keep,1].max()))


if __name__=="__main__":
    main()
