"""Referee's test: a state may be tuned to be quiet only during part of the slab. Blobs centred in a time window; Gamma = K K^T over that window plus a small multiple of 1.
Prints average blob variance over the ordinary vacuum inside the window: for that state, its floor, and for the state tuned to the whole diamond. Usage: window.py links.so N webs s"""
import sys,os
sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','quiet-vacuum'))
from web4 import *
from scipy.linalg import eigh
lib,N,webs,s=sys.argv[1],int(sys.argv[2]),int(sys.argv[3]),float(sys.argv[4]); out=[]
def W(G,D):
    l,U=eigh(G); r=(U*np.sqrt(l))@U.T; ri=(U/np.sqrt(l))@U.T; X=1j*(r@D@r); w,V=eigh(X); V=V[:,w>0]; Y=ri@V; return ((Y*w[w>0])@Y.conj().T).real
for k in range(webs):
    rng=np.random.default_rng(50+k); p,T=sprinkle(4,N,rng); D=link_rule(p,lib).toarray(); a=1.4*s; n=int(T/2/a)+1; g=np.arange(-n,n+1)*a
    z=np.stack(np.meshgrid(*[g]*4,indexing='ij'),-1).reshape(-1,4); z=z[np.linalg.norm(z[:,1:],axis=1)+abs(z[:,0])<T/2-s]
    F=np.exp(-((p[:,None]-z[None])**2).sum(-1)/(2*s*s))/(2*pi*s*s)**2; h=abs(z[:,0])<.12*T; vac=1/(16*pi**2*s*s); u=(16*pi**2*s**4)*a**4
    fl=lambda Q:np.abs(np.linalg.eigvalsh(1j*(Q.T@D@Q))).sum()/2/Q.shape[1]/vac; Fw=F[:,h]; row=[]
    for Q in (Fw,F):
        R=W(u*Q@Q.T+1e-3*np.eye(N),D); row+=[np.einsum('ij,ik,kj->',Fw,R,Fw,optimize=True)/h.sum()/vac,np.trace(R)/N]
    out.append([fl(Fw),*row,fl(F)])
o=np.array(out); print(f"N={N} T={T:.1f} s={s} webs={webs}, window |t|<{.12*T:.1f}: floor in window {o[:,0].mean():.4f} | state tuned to window {o[:,1].mean():.4f}, its mean W(x,x) {o[:,2].mean():.2f} | state tuned to whole diamond, seen in window {o[:,3].mean():.4f}, its mean W(x,x) {o[:,4].mean():.2f}")
