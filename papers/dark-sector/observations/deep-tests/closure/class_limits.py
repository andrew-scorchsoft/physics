"""Compare matched weak branches of increasing radius with the same standard model."""
from pathlib import Path
import argparse
import csv
import os
import subprocess
import numpy as np

HERE = Path(__file__).resolve().parent


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('executable',type=Path)
    p.add_argument('ini',type=Path)
    p.add_argument('cachedir',type=Path)
    args=p.parse_args()
    args.cachedir=args.cachedir.resolve()
    args.cachedir.mkdir(parents=True,exist_ok=True)
    # Resolve tables relative to a normal CLASS distribution if needed by its build.
    base='\n'.join(line for line in args.ini.read_text().splitlines() if not line.strip().startswith('root ='))
    reference=None
    output=[]
    for r in [0,64,128,256,512]:
        name=f'limit{r}'
        cfg=args.cachedir/(name+'.ini')
        prefix=args.cachedir/(name+'_')
        cfg.write_text(base+'\nroot = '+str(prefix)+'\n')
        env=os.environ.copy()
        env.update(OMP_NUM_THREADS='1',WARD_MODEL='weak' if r else 'reference')
        if r:
            env.update(WARD_X0=str(r),WARD_F0=str(1/(1+(64/r)**2*(1/.999-1))))
        subprocess.run([str(args.executable.resolve()),str(cfg)],env=env,check=True,stdout=subprocess.DEVNULL)
        file=sorted(args.cachedir.glob(name+'_*_cl_lensed.dat'))[-1]
        table=np.loadtxt(file)
        if r==0:
            reference=table
            continue
        assert np.array_equal(table[:,0],reference[:,0])
        for ell in [100,220,800,1000,1500,2000]:
            i=int(np.flatnonzero(table[:,0]==ell)[0])
            ratio=table[i,1:6]/reference[i,1:6]-1
            output.append([r,ell,ratio[0],ratio[1],ratio[2],ratio[4]])
    with (HERE/'class-limit.csv').open('w') as f:
        w=csv.writer(f);w.writerow(['radius','ell','fraction_TT','fraction_EE','fraction_TE','fraction_phiphi']);w.writerows(output)

if __name__=='__main__':main()
