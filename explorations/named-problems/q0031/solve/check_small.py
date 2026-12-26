"""Brute-force check of sprinkle.c on a small causal set (O(N^3) counting in numpy, dense solve)."""
import numpy as np, subprocess, sys
from math import comb; from scipy.linalg import solve_triangular
exe,ops=sys.argv[1:3]; out=subprocess.run([exe,sys.argv[3],"600","5",ops,"dump.txt"],capture_output=True,text=True)
d=np.loadtxt("dump.txt"); X=d[:,:4]; N=len(X)
dt=X[:,None,0]-X[None,:,0]; r2=((X[:,None,1:]-X[None,:,1:])**2).sum(-1); R=(dt>0)&(dt**2>r2); n=(R.astype(int)@R.astype(int))
for k,l in enumerate(open(ops)):
    f=l.split(); e,a,L=float(f[1]),float(f[2]),int(f[3]); b=[float(x) for x in f[4:5+L]]
    if f[-1]=="1": continue
    w=np.array([e*sum(b[m]*comb(j,m)*e**m*(1-e)**(j-m) for m in range(min(L,j)+1)) for j in range(N+1)])
    A=np.where(R,w[n],0)+a*np.eye(N); rhs=np.zeros(N); rhs[0]=a; phi=solve_triangular(A,rhs,lower=True)
    print(f[0],"max rel diff",abs(phi-d[:,4+k]).max()/abs(phi).max())
