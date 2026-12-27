"""D77. Verify constants and invert bounded tests. See TILT.md.
python check_tilt.py /tmp/c77 --run   # ~1 GB scratch, g++ and numpy
python check_tilt.py /tmp/c77         # reanalyse the existing blocks
"""
from pathlib import Path
from fractions import Fraction as F
from math import factorial,comb,log
from concurrent.futures import ThreadPoolExecutor
import subprocess, sys
import numpy as np

def constants():
    z=F(515,1000)
    for k in range(101):
        y=sum(b*comb(k,j)*3**(k-j) for j,b in enumerate(
            [80000,-893010,2729690,-4341160,3760800,-1336320]) if j<=k)
        assert abs(y)<z*79403*4**(k+1)
    assert F(55,4)*sum(comb(100,j)*3**(100-j) for j in range(6))/4**100 < z
    w=[factorial(2*j)*factorial(2*j+1) for j in range(34)]
    c=[(48*z)**j/v for j,v in enumerate(w)]
    a=[sum(c[i]*c[j-i] for i in range(j+1)) for j in range(34)]
    g=[]
    for j in range(33):
        g.append(a[j]+sum(48*z*z*a[i]*g[j-1-i]*w[i]*w[j-1-i]/w[j] for i in range(j)))
    assert sum((j-5)*x*24**j for j,x in enumerate(g))<0
    assert 2*a[33]*(24*(1+z))**33 < F(1,10**48)
    assert 2*48*z*24*(1+z)*w[16] < w[17]/2
    print('Exact coefficient checks passed')

def generate(root):
    root.mkdir(parents=True,exist_ok=False)
    exe=root.resolve()/'tilt'
    subprocess.run(['g++','-std=c++17','-O3',Path(__file__).with_name('path_tilt.cpp'),'-o',exe],check=True)
    def run(i):
        with open(root/f'{i}.log','w') as out:
            subprocess.run([exe,str(771000+i),'4000000',root/f'{i}.bin'],stderr=out,check=True)
    with ThreadPoolExecutor(8) as pool:
        list(pool.map(run,range(1,9)))

def analyse(root):
    n=0; total=0; A=np.zeros(3); Q=np.zeros((3,3)); mx=np.zeros(3)
    for i in range(1,9):
        v=float((root/f'{i}.log').read_text().split('total ')[-1])
        assert 1.43e-5<v<1.44e-5 and (not total or v==total)
        total=v
        x=np.fromfile(root/f'{i}.bin',dtype=np.float64).reshape(4000000,4)
        assert np.max(abs(x[:,1]-x[:,2]-x[:,3]))<1e-18
        y=x[:,:3]/total
        n+=len(y);A+=y.sum(axis=0);Q+=y.T@y;mx=np.maximum(mx,abs(y).max(axis=0))
        print('Block',i,'V, D8, D2',x[:,:3].mean(axis=0))
    print('Estimates',A*total/n,'max in proposal units',mx)
    # log(1+z) >= z-z^2/(2(1-r)) for all |z|<=r<1.
    # Certify a subset of rejected nulls, independent of a numerical root finder.
    def test(d,lam):
        r=lam*(abs(d)@mx+1e-40)
        if r>=1:return -np.inf
        return lam*(d@A-n*1e-40)-lam**2*(d@Q@d+n*1e-35)/(2*(1-r))
    for j,k,tmax,lam in [(1,0,.12,1.2),(2,0,.12,1.2),(2,1,1,1.5)]:
        est=A[j]/A[k]
        def bound(t,sign):
            d=np.zeros(3);d[j]=sign;d[k]=-t*sign
            return test(d,lam)
        print('Ratio',j,k,'point',est)
        if k==0: print('upper null at 10%, lower bound on log product',bound(.10,-1))
        for sign in [1,-1]:
            good=None
            for t in np.arange(0,tmax+1e-8,.0001)[::sign]:
                if bound(t,sign)>log(700)+.01:good=t
            assert good is not None and bound(0 if sign==1 else tmax,sign)>log(700)+.01
            print('lower' if sign==1 else 'upper',good,'log evidence',bound(good,sign) if good is not None else None)
    # Supplemental fixed one-sided test. Divide 1+λ(v−bias) by 1+λ target, then use log(1+x)≤x.
    print('V > 3e-9, log evidence at least',test(np.array([1.,0,0]),.15)-.15*n*3e-9/total-.01)
if __name__=='__main__':
    constants()
    if len(sys.argv)>1:
        root=Path(sys.argv[1])
        if '--run' in sys.argv:generate(root)
        analyse(root)

