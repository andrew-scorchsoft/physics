#!/usr/bin/env python3
"""A small Monte Carlo of the UNDEFORMED matrix integral (arXiv:2602.21281 eq. (4.22), C = 1, no regulator, no localisation).
It prints X_k = Z_k divided by eq. (4.23) without its p(k). Expect sum_{d|k} 1/d; the paper has p(k).
Needs torch and numpy. Run: python3 quick_mc.py [k N T L seed threads]. The default, k = 2, takes two or three minutes.
The matrix model and Pfaffian are the second agent's (explorations/go-for-gold/dinstantons/blind). The sampler here is a
rewrite: annealed importance sampling with Hamiltonian moves, from a Gaussian with a different width for each kind of mode.
Those widths came from that agent's pilot runs at k = 2. They affect the noise, not the answer. The quoted
error is too small (long-tailed weights): run several seeds and use their scatter. For k = 3 the Pfaffian's
overall sign depends on the order of the fermions, so only |X_3| means anything."""
import os, sys, math, time
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../../explorations/go-for-gold/dinstantons/blind'))
k,N,T,L,seed,thr = map(int, sys.argv[1:7] if len(sys.argv) > 6 else (2, 400, 100, 5, 49, 2))
import torch, numpy as np
from mm import Model, pfaff, cd
from ais import ref, summary
torch.set_num_threads(thr)
def var(k,ch=.061,c0=.325,ar=.512,w=.869):
    n=k*k; return torch.tensor([ar]*(4*(n-1))+([ch]*(n-1)+[c0])*6+[w]*(4*k))
def run(k,N,T,L,seed,s2):
    torch.manual_seed(seed); m=Model(k); D=m.dim; nf=m.nf; sc=(s2/s2.mean()).sqrt(); B=torch.randn(N,D)*s2.sqrt()
    T_=(m.ferm(torch.eye(D))-m.ferm(torch.zeros(1,D))).reshape(D,-1); TT=T_.reshape(D,nf,nf).transpose(1,2).reshape(D,-1).T.contiguous()
    def ug(B):
        B=B.detach().requires_grad_(True); s=m.bos(B); g,=torch.autograd.grad(s.sum(),B)
        with torch.no_grad():
            M=(B.to(cd)@T_).reshape(-1,nf,nf).numpy(); Mi=torch.from_numpy(np.linalg.inv(M)); ld=torch.from_numpy(np.linalg.slogdet(M)[1])
            return s.detach()-.5*ld, g-.5*(Mi.reshape(-1,nf*nf)@TT).real
    q=lambda B:(B*B/(2*s2)).sum(1)
    u,g=ug(B); lw=torch.zeros(N); lam=(torch.linspace(0,1,T+1)**2).tolist(); eps=.12; acc=0
    for t in range(1,T+1):
        l=lam[t]; lw-=(l-lam[t-1])*(u-q(B)); e=(eps*(.7+.6*torch.rand(N)))[:,None]*sc
        p=torch.randn_like(B); H0=(1-l)*q(B)+l*u+.5*(p*p).sum(1); X,ux,gx=B,u,g
        for _ in range(L):
            p=p-.5*e*((1-l)*X/s2+l*gx); X=X+e*p; ux,gx=ug(X); p=p-.5*e*((1-l)*X/s2+l*gx)
        ok=(torch.rand(N).log()<H0-(1-l)*q(X)-l*ux-.5*(p*p).sum(1))&torch.isfinite(ux)
        B=torch.where(ok[:,None],X,B);u=torch.where(ok,ux,u);g=torch.where(ok[:,None],gx,g)
        a=ok.double().mean().item(); eps*=1+.1*(a-.75); acc+=a/T
    pf=pfaff(m.ferm(B)); return lw+.5*torch.log(2*math.pi*s2).sum()+k*math.log(4), pf/pf.abs(), acc, B, m
t=time.time(); a,ph,acc,B,m=run(k,N,T,L,seed,var(k))
summary(a,ph,ref(k),"k=%d dims=%d N=%d T=%d L=%d seed=%d acc=%.2f t=%.0fs"%(k,m.dim,N,T,L,seed,acc,time.time()-t))
