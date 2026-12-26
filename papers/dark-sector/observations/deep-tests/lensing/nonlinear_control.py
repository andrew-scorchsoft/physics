"""Calculate an ordinary-cosmology Halofit control for matched lensing predictions."""
from pathlib import Path
import subprocess
import argparse
import os

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('class_exe',type=Path)
    p.add_argument('ref_ini',type=Path)
    p.add_argument('cache',type=Path)
    a=p.parse_args()
    cache=a.cache.resolve();cache.mkdir(parents=True,exist_ok=True)
    lines=[l for l in a.ref_ini.read_text().splitlines() if not l.split('=')[0].strip() in ('output','root','overwrite_root','l_max_scalars','non linear','non_linear','P_k_max_1/Mpc')]
    for name in ['linear','halofit']:
        cfg=cache/(name+'.ini')
        add=['output = tCl,pCl,lCl,mPk','l_max_scalars = 3100','P_k_max_1/Mpc = 10','overwrite_root = yes','root = '+str(cache/name)+'_']
        if name=='halofit':add+=['non_linear = halofit']
        cfg.write_text('\n'.join(lines+add)+'\n')
        subprocess.run([str(a.class_exe.resolve()),str(cfg)],env={**os.environ,'WARD_MODEL':'reference','OMP_NUM_THREADS':'1'},check=True)
