"""Download and reduce the two specified Planck PR3 temperature products; large originals stay in memory chunks."""
import argparse
import hashlib
import io
import json
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
from urllib.request import Request, urlopen

import numpy as np
from astropy.io import fits

BASE='https://irsa.ipac.caltech.edu/data/Planck/release_3/all-sky-maps/maps/component-maps/cmb/'
PRODUCTS=('nilc','commander')
NSIDE=2048
PARENT_NSIDE=64
CHILDREN=(NSIDE//PARENT_NSIDE)**2
TOTAL=12*PARENT_NSIDE**2
BLOCK=256 # Nside64 parents, eight MiB of input

def fetch(u,start,stop):
    for i in range(4):
        try:
            req=Request(f'{u}?block={start}-{stop}',headers={'Range':f'bytes={start}-{stop-1}'})
            with urlopen(req,timeout=90) as r:
                expected=f'bytes {start}-{stop-1}/'
                if not r.headers.get('Content-Range','').startswith(expected):
                    raise ValueError(f'Bad byte range for {u}: {r.headers.get("Content-Range")}')
                data=r.read()
                if len(data)!=stop-start: raise ValueError('Incomplete range')
                return data
        except (OSError,ValueError):
            if i==3: raise
            time.sleep(i+1)

def derive(out,threads):
    out.mkdir(exist_ok=True,parents=True)
    incl={}
    info={}
    for p in PRODUCTS:
        url=f'{BASE}COM_CMB_IQU-{p}_2048_R3.00_full.fits'
        headers=fetch(url,0,11520)
        with io.BytesIO(headers) as stream:
            fits.Header.fromfile(stream)
            h=fits.Header.fromfile(stream)
            offset=stream.tell()
        assert (h['NAXIS1'],h['NAXIS2'],h['NSIDE'],h['ORDERING'].strip())==(32,12*NSIDE**2,NSIDE,'NESTED')
        assert h['TTYPE1'].strip()=='I_STOKES' and h['TTYPE4'].strip()=='TMASK'
        assert all(h[f'TFORM{i}'].strip()=='1E' for i in range(1,9))
        assert h['TUNIT1'].strip().lower().startswith('k')
        cache=out/(p+'_blocks')
        cache.mkdir(exist_ok=True)
        def reduce(first):
            cache_file=cache/f'{first:06d}.npz'
            if cache_file.exists():
                with np.load(cache_file) as store:
                    return first,store['I'],store['mask'],str(store['digest'])
            start=offset+first*CHILDREN*32
            parents=min(BLOCK,TOTAL-first)
            buf=fetch(url,start,start+parents*CHILDREN*32)
            raw=np.frombuffer(buf,dtype='>f4').reshape(parents,CHILDREN,8)
            t=raw[:,:,0]
            mask=raw[:,:,3]
            if not np.all((mask==0)|(mask==1)): raise ValueError('Mask not binary')
            if np.any(t < -1e25) or not np.all(np.isfinite(t)): raise ValueError('UNSEEN or non-finite signal')
            t=t.mean(axis=1,dtype=float)
            mask=mask.mean(axis=1,dtype=float)
            digest=hashlib.sha256(buf).hexdigest()
            np.savez_compressed(cache_file,I=t,mask=mask,digest=digest)
            return first,t,mask,digest
        sky=np.empty(TOTAL); frac=np.empty(TOTAL); sums={}
        with ThreadPoolExecutor(threads) as pool:
            jobs=[pool.submit(reduce,i) for i in range(0,TOTAL,BLOCK)]
            for n,job in enumerate(as_completed(jobs),1):
                i,t,m,sha=job.result(); sky[i:i+len(t)]=t; frac[i:i+len(m)]=m; sums[i]=sha
                if n%24==0: print(f'{p} {n}/{len(jobs)}',flush=True)
        incl[p+'_I_K']=sky
        incl[p+'_mask_fraction']=frac
        info[p]={'url':url,'fields':[h['TTYPE1'],h['TTYPE4']],'offset':offset,'original_nside':NSIDE,
                 'pixels_per_chunk':BLOCK*CHILDREN,'input_data_bytes':TOTAL*CHILDREN*32,
                 'sha256_of_ordered_binary_chunk_hashes':hashlib.sha256(b''.join(bytes.fromhex(sums[i]) for i in sorted(sums))).hexdigest(),
                 'derived_I_little_f8_sha256':hashlib.sha256(sky.astype('<f8').tobytes()).hexdigest(),
                 'derived_mask_little_f8_sha256':hashlib.sha256(frac.astype('<f8').tobytes()).hexdigest()}
        np.savez_compressed(out/(p+'_nside64.npz'),I_K=sky,mask_fraction=frac)
        (out/(p+'_provenance.json')).write_text(json.dumps(info[p],indent=2)+'\n')
    np.savez_compressed(out/'planck_nside64.npz',**incl)
    (out/'provenance.json').write_text(json.dumps(info,indent=2)+'\n')
if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('out',nargs='?',default='.')
    ap.add_argument('--threads',type=int,default=10)
    args=ap.parse_args()
    derive(Path(args.out),args.threads)
