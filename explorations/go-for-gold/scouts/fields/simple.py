"""LP-free check on a (c3,d5) grid: positivity needs -0.4028 A(0)<=A(-T)<=A(0), and 1-phi(2q)<=4(1-phi(q)) etc. are implied.
Smallest violation delta such that -(0.4028+delta)A(0)<=A(-q^2)<=(1+delta)A(0) for all q<=qmax in all channels."""
import numpy as np;from coeffs import F
c3,d5=np.meshgrid(np.linspace(-.5,.7,241),np.linspace(-.3,.3,2401),indexing='ij')
def A(h,t):
    C=F[h];w=np.array([1/(1-t),1,t]);v=C@w;return v[0]+c3*v[1]+c3**2*v[2]+d5*v[3]
for qm in(5,6,8,10,12,20,30):
    worst=np.zeros_like(c3)
    for h in F:
        A0=A(h,0.);bad=A0<=0
        for q in np.linspace(.3,qm,13):
            r=A(h,-q*q)/np.where(bad,1,A0);worst=np.maximum(worst,np.maximum(r-1,-r-.4028))
        worst[bad]=9
    i=np.unravel_index(worst.argmin(),worst.shape);print("qmax",qm,"min delta %.3f at c3 %.3f d5 %.4f"%(worst[i],c3[i],d5[i]))
