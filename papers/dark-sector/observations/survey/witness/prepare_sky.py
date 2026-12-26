"""Generate the Nside64 child-pixel averages from the four unaltered NASA DR5 FITS products."""
import hashlib
from pathlib import Path
from urllib.request import urlopen
import numpy as np
from astropy.io import fits

BASE='https://lambda.gsfc.nasa.gov/data/map/dr5/'
SOURCES={
    'V':('skymaps/9yr/forered/wmap_band_forered_imap_r9_9yr_V_v5.fits','619231a58e3e2ba5dac9a348daf3ebd8ec72e93a72e2fda2e11706021b9cf29b'),
    'Q':('skymaps/9yr/forered/wmap_band_forered_imap_r9_9yr_Q_v5.fits','53461c88c9e3014be9adbe0265b5a339c5e2c3c291f98690303e552cde538880'),
    'KQ75':('ancillary/masks/wmap_temperature_kq75_analysis_mask_r9_9yr_v5.fits','888e7e22f0f242ce3ffdc3cf0ef117fd34d95d24de6386be1d5b39484b30601e'),
    'KQ85':('ancillary/masks/wmap_temperature_kq85_analysis_mask_r9_9yr_v5.fits','30608930b5a3a2154ff0e4d95b32dd3dcb8fda2151133153a1d59feb97ab8d63')}


def make_cache(dest, compact):
    dest.mkdir(exist_ok=True, parents=True)
    data={}
    for key,(source,sha) in SOURCES.items():
        path=dest/Path(source).name
        if not path.exists():
            buf=urlopen(BASE+source,timeout=100).read()
            if hashlib.sha256(buf).hexdigest()!=sha: raise ValueError('Download checksum mismatch')
            path.write_bytes(buf)
        if hashlib.sha256(path.read_bytes()).hexdigest()!=sha: raise ValueError(f'Checksum mismatch: {path}')
        with fits.open(path) as f:
            assert f[1].header['NSIDE']==512 and f[1].header['ORDERING']=='NESTED'
            data[key]=np.array(f[1].data['TEMPERATURE'],dtype=float).reshape(-1,64).mean(axis=1)
    np.savez_compressed(compact, **data)


if __name__=='__main__':
    import argparse
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('directory',nargs='?',default='.')
    args=ap.parse_args()
    dest=Path(args.directory)
    make_cache(dest, dest/'wmap_nside64.npz')
