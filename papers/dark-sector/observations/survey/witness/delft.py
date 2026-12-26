"""Reanalyse Hensen et al. 2015, 4TU DOI 10.4121/uuid:6e19e9b2-4a2d-40b5-8dd3-a660bf3c0a31.
Run: python delft.py [path/to/data.zip]. Python standard library only.
Archive's included analysis defines channel timing, invalid flags and RNG correction.
"""
import csv
import hashlib
import io
import json
import math
import sys
from pathlib import Path
from urllib.request import urlopen
from zipfile import ZipFile
URL = 'https://data.4tu.nl/file/e8cf2991-3153-48ad-b67d-dfd7d7d97fd3/289c4850-6ed5-45a3-8b19-de8671f873a8'
archive = Path(sys.argv[1]).read_bytes() if len(sys.argv) > 1 else urlopen(URL, timeout=40).read()
if hashlib.md5(archive).hexdigest() != '342f29f8288c46575818acd2acebd535':
    raise ValueError('Unexpected archive: checksum differs from the 4TU manifest')
counts = [[0]*4 for _ in range(4)]
candidates = accepted = 0
with ZipFile(io.BytesIO(archive)) as z, z.open('bell_open_data.txt') as f:
    for row in csv.reader(io.TextIOWrapper(f,encoding='utf8')):
        candidates += 1
        _,_,t1,c1,t2,c2,a,b,_,_,r1,r2,ex1,ex2,i1,i2 = map(int,row[1:])
        starts = [5426350,5425700]
        if c1 == c2 or not (starts[c1]<=t1<starts[c1]+52450 and
                             starts[c2]+250000<=t2<starts[c2]+302450):
            continue
        if (0<i1<=250) or (0<i2<=250) or ex1 or ex2:
            continue
        accepted += 1
        positive_a = 10620 < r1 <= 14320
        positive_b = 10620 < r2 <= 14320
        counts[2*a+b][2*(not positive_a)+(not positive_b)] += 1
samples=[sum(row) for row in counts]
correlated=[row[0]+row[3] for row in counts]
E=[2*k/n-1 for k,n in zip(correlated,samples)]
S=E[0]+E[1]+E[2]-E[3]
k=sum(correlated[:3]) + samples[3]-correlated[3]
def tail(p):
    return sum(math.comb(accepted,j)*p**j*(1-p)**(accepted-j) for j in range(k,accepted+1))
tau=2*5.4e-6
result={'candidates':candidates,'accepted':accepted,'counts_pp_pm_mp_mm_by_ab':counts,'n_by_ab':samples,
        'correlations':E,'S':S,'conventional_SE':math.sqrt(sum((1-e*e)/n for e,n in zip(E,samples))),
        'wins':k,'fair_input_bound':tail(.75),'published_RNG_corrected_bound':tail(.75+3*(tau+tau*tau))}
print(json.dumps(result,indent=2))
