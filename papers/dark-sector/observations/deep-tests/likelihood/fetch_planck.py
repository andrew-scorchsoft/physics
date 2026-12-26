#!/usr/bin/env python3
"""Fetch and SHA256-verify the pinned high- and low-multipole Planck 2018 measurements."""
import hashlib
import json
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from urllib.request import urlopen

PIN = '2c0d0f67e59ce781654cf62dd7fb10757b0e60be'
HIGH = 'https://raw.githubusercontent.com/heatherprince/planck-lite-py/'+PIN+'/data/'
LOW = 'https://github.com/CobayaSampler/planck_native_data/releases/download/v1/'


def source(name):
    if name.endswith('.zip'):
        return LOW+name
    if name=='Dl_planck2015fit.dat':
        return HIGH+name
    return HIGH+'planck2018_plik_lite/'+name


def main():
    here = Path(__file__).resolve().parent
    expected = json.loads((here/'source_hashes.json').read_text())
    data = here/'data'
    data.mkdir(exist_ok=True)

    def fetch(item):
        name, digest = item
        target = data/name
        if target.is_file() and hashlib.sha256(target.read_bytes()).hexdigest()==digest:
            return name
        with urlopen(source(name), timeout=90) as response:
            contents = response.read()
        if hashlib.sha256(contents).hexdigest()!=digest:
            raise ValueError('Unexpected hash for '+name)
        target.write_bytes(contents)
        return name

    with ThreadPoolExecutor(max_workers=4) as pool:
        for filename in pool.map(fetch, expected.items()):
            print(filename)


if __name__=='__main__':
    main()
