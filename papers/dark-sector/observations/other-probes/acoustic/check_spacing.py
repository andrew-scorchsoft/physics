"""Descriptive peak-to-peak spacings in two ground-based TT data products."""
import argparse
import csv
import hashlib
import io
from pathlib import Path
import urllib.request

import numpy as np
from scipy.signal import find_peaks

HERE=Path(__file__).resolve().parent
URL='https://lambda.gsfc.nasa.gov/graphics/tt_spectrum/TT_data_2026feb_csv_format.dat'
DIGEST='928c892f90251cd02934a5c399622a5048156a91e1c6a1aafb7d95bab412c3ad'
EXPERIMENTS=['ACT_DR6_2025','SPT-3G_D1_2025']


def run(data,output):
    if hashlib.sha256(data).hexdigest()!=DIGEST:
        raise ValueError('Input differs from the archived NASA TT plotting release')
    rows={name:[] for name in EXPERIMENTS}
    for row in csv.reader(io.StringIO(data.decode())):
        if row and row[0].strip() in rows:
            rows[row[0].strip()].append((float(row[2]),float(row[4]),float(row[5])))
    output.mkdir(exist_ok=True,parents=True)
    with (output/'peak-spacings.csv').open('w') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(['experiment','low_ell','high_ell','min_prominence_uK2','peak_bin_centres',
                    'consecutive_bin_spacings','median_delta_ell'])
        for name in EXPERIMENTS:
            a=np.asarray(rows[name])
            for low,high in ((600,2300),(700,2000)):
                sub=a[(a[:,0]>=low)&(a[:,0]<=high)]
                for prominence in (20,35,50):
                    # Peak selection has no template or imposed minimum peak distance.
                    pk=find_peaks(sub[:,1],prominence=prominence)[0]
                    x=sub[pk,0]
                    d=np.diff(x)
                    if len(d)<2: raise ValueError('Too few extrema')
                    w.writerow([name,low,high,prominence,' '.join(f'{i:.1f}' for i in x),
                                ' '.join(f'{i:.1f}' for i in d),float(np.median(d))])
    with (output/'bandpowers.csv').open('w') as f:
        w=csv.writer(f,lineterminator='\n'); w.writerow(['experiment','ell','D_ell_uK2','sigma_uK2'])
        for name in EXPERIMENTS:
            w.writerows((name,*row) for row in rows[name] if 600<=row[0]<=2300)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--input',type=Path)
    p.add_argument('--output',type=Path,default=HERE)
    args=p.parse_args()
    run(args.input.read_bytes() if args.input else urllib.request.urlopen(URL,timeout=30).read(),args.output)
