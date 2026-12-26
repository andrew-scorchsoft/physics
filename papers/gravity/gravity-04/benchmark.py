"""Exact solvable wave tests independent of the charged backgrounds."""
from pathlib import Path
import csv
import numpy as np
from response import covariance,optimise


def main():
    rows=[]
    for n in (80,160,320,640):
        z=np.linspace(0.,2.,2*n+1)
        u=.6
        a=np.arctanh(u)
        c=1-u*u
        vs=-2/np.cosh(z)**2
        ve=-2/np.cosh(z+a)**2
        # Supply the exact normalised constant c/(2u) in the regular kernel.
        dt,ds,s,j=covariance(vs,ve,1/n,2*c/u)
        step=np.arange(1,9)*n//4
        L=step/n
        r,p=optimise((dt,ds,s,j),step)
        tr=(L-np.tanh(L))/2
        tp=(u*u*L+c*u*np.sinh(L)/(np.sinh(L)+u*np.cosh(L)))/2
        err=[max(abs(j-c*np.exp(-u*2*z)/(2*u))),max(abs(s)),
             max(abs(tr-r)),max(abs(tp-p))]
        print(n,err)
        if rows:assert max(np.array(err)/rows[-1][1:])<.26
        rows.append([n,*err])
    assert max(rows[-1][1:])<5.e-7
    with Path(__file__).with_suffix('.csv').open('w',newline='') as dst:
        w=csv.writer(dst,lineterminator='\n')
        w.writerow('density current_kernel shear_kernel shear_cost current_cost'.split())
        w.writerows([[f'{x:.12g}' for x in row] for row in rows])


if __name__=='__main__':
    main()
