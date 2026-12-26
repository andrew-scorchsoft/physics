#!/usr/bin/env python3
"""Fetch only two public CANUCS V1 Bullet Cluster files, verifying their content hashes."""
import argparse
import hashlib
from pathlib import Path
from urllib.parse import urlencode
from urllib.request import urlopen
from prepare_merger import EXPECTED


BASE='https://www.dropbox.com/scl/fo/vrat9opa0ik4nt9xjbkju/AFmi2G8cZ50dkzzYTBj_yac'


def main():
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('out',type=Path);args=ap.parse_args()
    args.out.mkdir(parents=True,exist_ok=True)
    for name,digest in EXPECTED.items():
        params=dict(rlkey='5v1uby7rl0oruag4ssewfn69k',dl=1,subfolder_nav_tracking=1,preview='v1/sample_model/'+name)
        with urlopen(BASE+'?'+urlencode(params,safe='/'),timeout=90) as response:
            if name not in response.headers.get('Content-Disposition',''):
                raise ValueError('URL did not return the named individual file')
            data=response.read(16000000)
        if hashlib.sha256(data).hexdigest()!=digest:raise ValueError('published file checksum changed')
        (args.out/name).write_bytes(data);print(name,len(data),digest)


if __name__=='__main__':main()
