"""Does removing the local random mass phi*(B1) cure the growth? Null plane wave k*lk=0.7 for all past; mean solution cos(kx-kt) exact.
ops: (eps in .3,.1,.03) x (count plain, count subtracted, volume plain, volume subtracted); also count a->mean only control via k=0? """
import numpy as np, sys, glob
from r5_tables import btilde,wv,NT,NJ
from r1_zeros import L5,pi,C
from scipy.interpolate import CubicSpline
xg,wg=np.polynomial.legendre.leggauss(400)
def tabs(a,b,k):
    t=np.arange(NJ)*.02; kap=np.zeros(NJ)
    for i,tt in enumerate(t):
        if tt==0: continue
        top=min(tt,5.); A=np.arcsin(top/tt); th=(xg+1)*A/2; ta=tt*np.sin(th); r=tt*np.cos(th); W=wg*A/2*r
        kap[i]=4*pi*np.sum(W*ta*r*np.sinc(k*r/pi)*wv(b,C*ta**4))
    # phi_mean=exp(ik(x-t)); J=exp(-ikt)[a+int_0^t kap(s) e^{iks} ds]
    I=CubicSpline(t,kap*np.cos(k*t)).antiderivative()(t)+1j*CubicSpline(t,kap*np.sin(k*t)).antiderivative()(t)
    return np.exp(-1j*k*t)*(a+I)
K=.7; E=[.3,.1,.03]
def ops(): return [(e,kd,sb) for e in E for kd in (0,1) for sb in (0,1)]
if sys.argv[1]=="write":
    a,b=L5; J=tabs(a,b,K); W=tabs(a,b,0.).real-a; print("J tail (should ->0)",J[::200])
    with open(sys.argv[2],"w") as f:
        f.write("%d\n"%len(ops()))
        for e,kd,sb in ops():
            tab=btilde(b,e) if kd==0 else e*wv(b,np.arange(NT)*.01)
            f.write("%.17g %.17g %d %d\n"%(a,e,kd,sb)); 
            for arr in (tab,J.real,J.imag,W): f.write(" ".join("%.15g"%x for x in arr)+"\n")
            f.write("%g\n"%K)
else:
    fs=sorted(glob.glob(sys.argv[2])); L=[]
    for fn in fs:
        a=np.fromfile(fn); N,no=int(a[0]),int(a[1]); L.append((a[3:3+4*N].reshape(N,4),a[3+4*N:].reshape(N,no)))
    print(len(fs),"sprinklings; entries: mean square of (phi - exact mean wave), then median |phi - mean|")
    for o,(e,kd,sb) in enumerate(ops()):
        print("eps",e,["count","volume"][kd],["plain","local B1 subtracted"][sb])
        r=[]
        for lo in np.arange(0,13,1.4):
            d=[]
            for p,ph in L:
                k=(p[:,0]>=lo)&(p[:,0]<lo+1.4); lk=e**-.25; d.append(ph[k,o]-np.cos(K*(p[k,1]-p[k,0])/lk))
            d=np.concatenate(d); 
            if len(d)>60: r.append("%.1f: %.3g (%.2g)"%(lo+.7,np.mean(d*d),np.median(abs(d))))
        print("   "+" | ".join(r))
