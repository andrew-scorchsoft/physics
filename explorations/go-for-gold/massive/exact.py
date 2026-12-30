"""Exact t, coupling and x dependence of all sum rules a_2,a_3 (97 helicity classes).
Ansatz: a_N = (-t)^(p/2) [P/(1-t)+Q/(-t)+c0+c1 t], p=0 or 1 by parity of total helicity change; polynomial in (b2,b3) deg 2 and x deg 2.
Then rewrite b2,b3 -> c3=(1+b2+b3)/6, d5=-(1+b2+2b3)/48 (map found in validate.py)."""
import numpy as np,arcs,pickle,itertools,sympy as sp
from multiprocessing import Pool
R=arcs.REP;ts=[-.4,-.9,-1.7,-2.9,-4.4,-6.3];XX=[1.,.8,.55,.3]
CD=[(.25,-.03),(.35,-.03),(.15,-.03),(.25,.07),(.35,.07)]        # (c3,d5): 1,c3,c3^2,d5,c3*d5
def b(c3,d5):  # invert the map
    S=6*c3-1;T=-48*d5-1;b3=T-S;return S-b3,b3
def job(a): x,cd,t=a;return arcs.arcs(t,x,*b(*cd),Ns=(2,3))
if __name__=="__main__":
    jobs=list(itertools.product(XX,CD,ts))
    with Pool(4) as P: r=np.array(P.map(job,jobs)).reshape(len(XX),len(CD),len(ts),len(R),2)
    t=np.array(ts);Mt=np.array([1/(1-t),-1/t,t**0,t]).T
    Mc=np.array([[1,c,c*c,d,c*d] for c,d in CD]);Mx=np.array([[1,x,x*x] for x in XX])
    c3,d5,x,T=sp.symbols('c3 d5 x t');out={};worst=0
    for k,N in enumerate((2,3)):
        for i,h in enumerate(R):
            p=(abs(h[0]-h[2])+abs(h[1]-h[3]))%2;v=r[:,:,:,i,k]/(-t)**(p/2)
            C=np.linalg.lstsq(Mt,v.reshape(-1,len(ts)).T,rcond=None)[0];res=abs(Mt@C-v.reshape(-1,len(ts)).T).max()
            C=C.reshape(4,len(XX),len(CD));C=np.einsum('pc,txc->txp',np.linalg.inv(Mc),C)
            D=np.linalg.lstsq(Mx,C.transpose(1,0,2).reshape(len(XX),-1),rcond=None)[0];res=max(res,abs(Mx@D-C.transpose(1,0,2).reshape(len(XX),-1)).max());worst=max(worst,res)
            D=D.reshape(3,4,5);D[abs(D)<1e-6]=0
            if not D.any(): continue
            f=0;tf=[1/(1-T),-1/T,1,T];cf=[1,c3,c3**2,d5,c3*d5]
            for a in range(4):
                e=0
                for q in range(3):
                    for j in range(5):
                        w=D[q,a,j]
                        if w:
                            if p==0 and True:
                                rr=sp.nsimplify(w,rational=True,tolerance=1e-7)
                                z=sp.nsimplify(w**2*sp.sign(w),rational=True,tolerance=1e-7) if rr.q>2000 else None
                                w=rr if z is None else sp.sign(w)*sp.sqrt(abs(z))
                            else: z=sp.nsimplify(w*w,rational=True,tolerance=1e-6);w=sp.sign(w)*sp.sqrt(z)
                            e+=w*x**q*cf[j]
                f+=sp.factor(e)*tf[a]
            out[N,h]=(p,D,f,res);print(N,h,"sqrt(-t)*" if p else "",f,"  resid %.0e"%res,flush=True)
    pickle.dump({k:(v[0],v[1],str(v[2])) for k,v in out.items()},open('exact.pkl','wb'));print("worst residual",worst)
