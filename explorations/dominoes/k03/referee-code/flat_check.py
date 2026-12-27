"""Refit of the flat 3+1 runs: correlation between times, and chi2 against beta with a free constant. Run from the k03 folder."""
import glob,numpy as np
from scipy.optimize import curve_fit
S=[]
for f in sorted(glob.glob('runs/flat3-*.txt')):
    S.append({int(l.split()[0]):float(l.split()[3]) for l in open(f) if l[0]!='#'})
T=[16,23,32,45,64,91,128]; M=np.array([[s[t] for t in T] for s in S]); R=np.corrcoef(M.T)
print('corr between times'); print(np.round(R,2))
m=M.mean(0); C=np.cov(M.T)/len(S)
import itertools
rng=np.random.default_rng(3)
for t0 in (16,23,32):
    k=[i for i,t in enumerate(T) if t>=t0]; x=np.array([T[i] for i in k],float)
    # paired across seeds: fit each seed
    for lab,f in (('power',lambda t,A,b:A*t**(2*b)),):
        b=[curve_fit(f,x,v[k],p0=(.2,.17),sigma=v[k]*x**.6)[0][1] for v in M]; print(t0,'per-seed power b %.4f +- %.4f'%(np.mean(b),np.std(b,ddof=1)/7**.5))
    # scan beta with free constant: chi2 with diagonal errors
    e=np.sqrt(np.diag(C))[k]
    for tb in (.15,.1583,.1667,.175,.1845,.195,.205,.22):
        X=np.vstack([x**(2*tb),np.ones_like(x)]).T; c=np.linalg.lstsq(X/e[:,None],m[k]/e,rcond=None)[0]; print('   beta %.4f const %.3f chi2 %.2f/%d'%(tb,c[1],(((m[k]-X@c)/e)**2).sum(),len(x)-2))
