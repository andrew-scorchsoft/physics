"""Fetch immutable H0LiCOW and Pantheon+ data into the current directory."""
import argparse
import hashlib
import json
from pathlib import Path
import shutil
from urllib.parse import quote
from urllib.request import urlopen

HERE = Path(__file__).resolve().parent
LENS_COMMIT = '57cf97357e16a94ba0065472bd4185cfbc604aa3'
SN_COMMIT = '82af1443540fa9e046c317545c9b93cbbad573f8'


def fetch(url, dest, check):
    if dest.exists() and check(dest):
        return
    dest.parent.mkdir(parents=True, exist_ok=True)
    tmp = dest.with_suffix(dest.suffix+'.partial')
    with urlopen(url, timeout=120) as source, tmp.open('wb') as out:
        shutil.copyfileobj(source, out)
    if not check(tmp):
        raise ValueError('Checksum failed: '+str(dest))
    tmp.replace(dest)


def git_digest(p):
    h = hashlib.sha1(b'blob '+str(p.stat().st_size).encode()+b'\0')
    with p.open('rb') as stream:
        for block in iter(lambda: stream.read(2**20),b''):
            h.update(block)
    return h.hexdigest()


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('directory',type=Path)
    args=parser.parse_args()
    for rel,sha in json.loads((HERE/'chain-hashes.json').read_text()).items():
        url='https://raw.githubusercontent.com/shsuyu/H0LiCOW-public/'+LENS_COMMIT+'/'+quote(rel,safe='/')
        fetch(url,args.directory/'lenses'/rel,lambda p:git_digest(p)==sha)
    files={
      'sn.dat':('Pantheon+SH0ES.dat','1cb0fc379ef066afdc2ffd1857681cc478024570d8a3eba284fb645775198cf8'),
      'cov.dat':('Pantheon+SH0ES_STAT+SYS.cov','abf806d966485e64afdb359c87bffc0ecc00d05eff0a31ced66f247385df0fdc')
    }
    for dest,(upstream,sha) in files.items():
        base='https://raw.githubusercontent.com/PantheonPlusSH0ES/DataRelease/'+SN_COMMIT+'/Pantheon%2B_Data/4_DISTANCES_AND_COVAR/'
        fetch(base+quote(upstream),args.directory/'pantheon'/dest,lambda p:hashlib.sha256(p.read_bytes()).hexdigest()==sha)
