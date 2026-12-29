"""Recompute in 50 digits every family-A case that double precision put above 1-1e-6 in gr_attack.py.
Also: Wilson-type and transverse checks, and the lowest edge of a continuum."""
import numpy as np, mpmath as mp, re
src=open(__file__.replace('gr_recheck','gr_attack')).read()
exec(src[:src.index("# Family B")].replace("r1=max(r1,dE*np.sin(k/2)/np.sinh(E/2)); n1+=1","r=dE*np.sin(k/2)/np.sinh(E/2); r1=max(r1,r); hot.append((m,k,i,r,'R1')) if r>1-1e-6 else None; n1+=1")
 .replace("E=2*np.arcsinh(np.sqrt(w[0])/2); r2=","E=2*np.arcsinh(np.sqrt(w[0])/2); r=np.tanh(E/4)/(c0*np.tan(k/4)); hot.append((m,k,0,r,'R2')) if r>1-1e-6 else None; r2=").replace("t0=time.time()","t0=time.time(); hot=[]"))
mp.mp.dps=50
def lev(m,u):
    M,A0,A1,X=[mp.matrix(a.tolist()) if not np.isscalar(a) else a for a in m]; N=M.rows
    H=lambda a:(a+a.H)/2
    M,A0,A1,X=map(H,(M,A0,A1,X))
    # repair rounding in M so that the model is exactly positive / exactly massless
    ev,Q=mp.eighe(M); d=[mp.mpf(0) if e<1e-10*max(1,ev[N-1]) else e for e in ev]; M=Q*mp.diag(d)*Q.H
    a0=A0+mp.eye(N)*mp.mpf(10)**-9; a1=A1+mp.eye(N)*mp.mpf(10)**-9   # more positive, never less
    L=mp.cholesky(a0-X*u); Li=L**-1; B=Li*(M+a1*u)*Li.H; w,V=mp.eighe((B+B.H)/2); V=Li.H*V
    dw=[mp.re((V[:,i].H*(a1+w[i]*X)*V[:,i])[0]) for i in range(N)]
    return w,dw
m1=m2=mp.mpf(0); 
hot.sort(key=lambda h:-h[3]); sel=[h for h in hot if h[4]=='R1'][:60]+[h for h in hot if h[4]=='R2'][:60]
for m,k,i,r,tag in sel:
    kk=mp.mpf(k); w,dw=lev(m,4*mp.sin(kk/2)**2); E=2*mp.asinh(mp.sqrt(w[i])/2)
    if tag=='R1': m1=max(m1,abs(dw[i])*mp.sin(kk)/mp.sinh(E)*mp.sin(kk/2)/mp.sinh(E/2))
    else:
        e=mp.mpf(10)**-12; w0,_=lev(m,e*e); m2=max(m2,mp.tanh(E/4)/(mp.sqrt(w0[0])/e*mp.tan(kk/4)))
print(len(hot),"cases near or above 1; worst",len(sel),"at 50 digits: 1-max R1=%s  1-max R2=%s"%(mp.nstr(1-m1,3),mp.nstr(1-m2,3)))
