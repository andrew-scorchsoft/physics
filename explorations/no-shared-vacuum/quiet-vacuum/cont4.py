"""What both recipes give in smooth space: averaged link rule exp(-V), no points at all, same diamond. A blob centred on the axis is
spherically symmetric, so only the angle-averaged kernels in (t,r) matter. Added after the first state4 run, since the averaged rule
on random points still carries the randomness of the points. Usage: cont4.py T h s0 lam"""
import sys,numpy as np
from math import pi
from scipy.special import erf
from scipy.linalg import eigh
KA=1/(2*pi*6**.5); v=pi/24
def cont(T,h,s0=1.5,lam=1.,sig=(1.,1.5,2.5,4.),tc=(0.,),rule="mean"):
    n=int(round(T/2/h)); h=T/2/n; t=(np.arange(-n,n)+.5)*h; r=(np.arange(n)+.5)*h; a,b=[q.ravel() for q in np.meshgrid(t,r,indexing='ij')]; k=b<T/2-abs(a)-1e-9; a,b=a[k],b[k]; mu=4*pi*b*b*h*h
    dt=a[None]-a[:,None]; hi=np.maximum(dt**2-(b[:,None]-b)**2,0); lo=np.maximum(dt**2-(b[:,None]+b)**2,0); I=lambda s:np.sqrt(pi/(4*v))*erf(np.sqrt(v)*s)
    rr=np.outer(b,b); q=np.sqrt(np.outer(mu,mu)); A=KA*np.sign(dt)*(I(hi)-I(lo))/(4*rr)*q; out=[]
    fs=[np.exp(-((a-c)**2+b*b)/(2*s*s))/(2*pi*s*s)**2*np.sqrt(mu)*(4*pi*s) for s in sig for c in tc]
    for g in (0,1):
        if g:
            z=rr/(2*s0*s0); K=np.exp(-dt**2/(4*s0*s0)-(b[:,None]-b)**2/(4*s0*s0))*(1-np.exp(-2*z))/(2*z)*q*lam; l,U=eigh(K); l=1+np.maximum(l,0); H=(U*l**.5)@U.T; Hi=(U/l**.5)@U.T; X=H@A@H
        else: X=A; Hi=None
        w,V=eigh(X.T@X); w=np.sqrt(np.maximum(w,0))/2
        out.append([w@((V.T@(f if Hi is None else Hi@f))**2) for f in fs])
    return np.array(out)
if __name__=="__main__":
    h,s0,lam=float(sys.argv[1]),float(sys.argv[2]),float(sys.argv[3])
    for T in map(float,sys.argv[4:]): o=cont(T,h,s0,lam); print(f"T={T} h={h} s0={s0} lam={lam} blob variance / ordinary vacuum, widths 1 1.5 2.5 4: SJ "+" ".join(f"{x:.4f}" for x in o[0])+" | smooth first "+" ".join(f"{x:.4f}" for x in o[1]),flush=True)
