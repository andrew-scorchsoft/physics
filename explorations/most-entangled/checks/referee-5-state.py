"""Theorems 2, 7, 8 and Lemma 5 by a separate route: a full-line vacuum check, a lattice of coupled oscillators, and momentum tests.
s=2artanh(r/R); A=-d^2+l(l+1)/sinh^2 s, B=A+V, V=1/(1+cosh s).  One core: export OMP_NUM_THREADS=1.  Half a minute."""
import numpy as np, scipy.linalg as sl
from scipy.special import hyp2f1,gammaln
P=np.pi; S,n=36.,3600; h=S/n; s=(np.arange(n)+.5)*h; V=1/(1+np.cosh(s)); coth=lambda x:1/np.tanh(x)
def spec(l,g):
    D=np.full(n,2/h**2); D[-1]/=2     # free end at large s: a clamped end costs 1/S (3%) through the slowest waves
    e,U=sl.eigh_tridiagonal(D+l*(l+1)/np.sinh(s)**2+g*V,np.full(n-1,-1/h**2)); return np.sqrt(e),U
def Ql(l,z): return np.exp(.5*np.log(P)+gammaln(l+1)-gammaln(l+1.5)-(l+1)*np.log(2*z))*hyp2f1(l/2+1,l/2+.5,l+1.5,1/z**2)
bump=lambda y:np.where((y>0)&(y<1),np.sin(P*np.clip(y,0,1))**2,0)
nrm=lambda f:f/np.sqrt((f*f).sum()*h); ip=lambda u,v:(u*v).sum()*h
print('A. flat-space vacuum <phi phi>=Q_l(chi)/2pi against thermal C, bumps on two disjoint windows')
for l in (2,5,12):
    a,U=spec(l,0); f=nrm(bump(s-1)); g=nrm(bump(s-2.5)); r=np.tanh(s/2); i,j=f>0,g>0
    chi=(r[i][:,None]**2+r[j][None]**2)/(2*r[i][:,None]*r[j][None])
    print('  l=%d  %.8f  %.8f'%(l,(f[i][:,None]*Ql(l,chi)*g[j][None]).sum()*h*h/(2*P),ip(f,U@(coth(P*a)/(2*a)*(U.T@g)))))
print('B. constants of Lemma 5: G_D, v*, guaranteed c_1 and c')
m=2000; H=1/m; y=(np.arange(m)+.5)*H; f=bump(y); f/=np.sqrt((f*f).sum()*H)
GD=sl.solveh_banded(np.array([np.full(m,-1/H**2),np.full(m,2/H**2+4)]),f); k=np.exp(-1)
vs=.25+(.25+1/(2*P))*np.cosh(k)/k*(f.sum()*H)**2; print('  (f,G_D f)=%.4f |G_D f|^2=%.5f v*=%.3f  c_1=%.5f  c=%.6f'%((f*GD).sum()*H,(GD*GD).sum()*H,vs,.3/P*(f*GD).sum()*H,.3/P*(GD*GD).sum()*H/vs))
print('   l  max(pot+V+1)  min lV   l(Vf,Cf)   (f,Cf)  drop phi*l  RISE pi*l   gain*l^2 lattice  formula')
for l in (2,4,8,16,32,64,128,256):
    a,U=spec(l,0); b,W=spec(l,1); yy=s-np.log(2*l); f=nrm(bump(yy)); w=(yy>=0)&(yy<=1)
    c=U.T@f; e=W.T@f; ca=coth(P*a)/2; cb=coth(P*b)/2
    v=(c*c/a*ca).sum()*h; vq=(e*e/b*cb).sum()*h; p=(c*c*a*ca).sum()*h; pq=(e*e*b*cb).sum()*h
    Cf=U@(ca/a*c); bV=ip(V*f,Cf); eta=-.25*bV/p/1.5; dq=0
    # lattice: transform the covariance itself and take tr(Pi)+tr(B Phi)
    dPhi=eta*(np.outer(f,Cf)+np.outer(Cf,f))+eta**2*np.outer(f,f)*v; ACf=U@(a*ca*c); et=1/(1+eta)-1
    dPi=et*(np.outer(f,ACf)+np.outer(ACf,f))+et**2*np.outer(f,f)*p
    BP=(2/h**2+l*(l+1)/np.sinh(s)**2+V)*np.diag(dPhi); BP=BP.sum()-2/h**2*np.diag(dPhi,1).sum()
    lat=-P*h*(np.trace(dPi)+BP); Bf=(e*e*b*b).sum()*h
    form=-P*(((1+eta)**-2-1+2*eta)*p+2*eta*bV+eta**2*Bf*v)
    print('%4d   %.3f       %.4f   %.4f    %.4f   %.4f      %.4f      %.5f          %.5f'%(l,(l*(l+1)/np.sinh(s[w])**2+V[w]+1).max(),(l*V[w]).min(),l*bV,v,l*(1-vq/v),l*(pq/p-1),lat*l*l,form*l*l),flush=True)
print('C. flow at large times: l*(F(t)/F(0)-1) for phi(f_l) and pi(f_l); a limit that is not zero means the flow fails at that t')
ts=(.1,1.,P,2*P,10.)
for l in (16,64,256):
    a,U=spec(l,0); b,W=spec(l,1); ca=coth(P*a)/2; o=[]
    f=nrm(bump(s-np.log(2*l))); e=W.T@f; F0=((U.T@f)**2/a*ca).sum(); G0=((U.T@f)**2*a*ca).sum()
    for t in ts:
        u,w=U.T@(W@(np.cos(t*b)*e)),U.T@(W@(np.sin(t*b)/b*e)); o.append((l*(((u*u/a+w*w*a)*ca).sum()/F0-1)))
        u,w=U.T@(W@(-np.sin(t*b)*b*e)),u; o.append((l*(((u*u/a+w*w*a)*ca).sum()/G0-1)))
    print('  l=%3d '%l+'  '.join('t=%.2f: %+.4f %+.4f'%(t,*o[2*i:2*i+2]) for i,t in enumerate(ts)))
