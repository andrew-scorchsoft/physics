"""Descriptive same-event contrasts, separate from prospective scoring.
python paired.py RAW writes paired.csv and seeds.csv
"""
from pathlib import Path
import sys
import numpy as np
from analyse import emit
from reduce import windows
from simulate import DESIGN,height


def main(folder):
    rows,counts = [],[]
    for eps,nk,base,total in DESIGN:
        T = height(nk)
        start = windows(nk)[2]
        for seed in range(base,base+total):
            with np.load(folder/f'{seed}.npz') as data:
                t,r,f = data['t'],data['r'],data['field']
            assert np.isfinite(f).all()
            counts.append([seed,eps,nk,T,len(t),(t<1).sum(),(t<.7).sum(),
                           abs(f).max(),abs(f[f!=0]).min()])
            use = r < .4*np.minimum(t,T-t)+.3
            for j,x in enumerate(start):
                idx = use & (t>=x)&(t<x+1.25)
                for k in range(2):
                    a = f[idx,:,k,0]
                    for l,m,name in ((0,2,'count-smooth'),(1,2,'grid-smooth'),(0,1,'count-grid')):
                        u,v = a[:,l],a[:,m]
                        xy = u@v
                        ux,vx = u@u,v@v
                        dev = (u-v)@(u-v)
                        rows.append([seed,eps,nk,6+2*k,j+1,name,len(u),ux,vx,xy,dev,
                                     np.sign(u).dot(np.sign(v))])
    emit('seeds',['seed','eps','nk','height','N','layer','compact','max_abs','min_nonzero'],counts)
    emit('paired',['seed','eps','nk','layers','window','weights','n','sum_u2','sum_v2',
                   'sum_uv','sum_diff2','sum_sign_product'],rows)


if __name__=='__main__':
    main(Path(sys.argv[1]))
