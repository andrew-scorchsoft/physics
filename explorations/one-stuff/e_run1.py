import numpy as np, sys
from e_growth import *
self_test()
# exact identity for q-body H: mean probe energy of a single Majorana = -2 q <H>/N
s=Sys(H_model('SYK4',np.random.default_rng(3))).th(2.);print('mean eps %.6f, -2qE/N %.6f'%(np.mean([s.eps(s.probe(c,0,-1)) for c in chi]),-8*s.Eb/N))
# large q (Qi-Streicher eq 5.7, alpha=J cos u, u=pi v/2; q eps=2J sin u): S''-(2 alpha)^2 S = (q eps)^2
import sympy as sp
t,J,u=sp.symbols('t J u',positive=True);a=J*sp.cos(u);Sq=1+2*(J/a)**2*sp.sinh(a*t)**2
print('large-q identity residual:',sp.simplify((sp.diff(Sq,t,2)-4*a**2*Sq-(2*J*sp.sin(u))**2).rewrite(sp.exp)))
ND=12
def avg(kind,scale_beta,**k):
    out=[]
    for seed in range(ND):
        s=Sys(H_model(kind,np.random.default_rng(100+seed),**k)).th(scale_beta)
        for j in range(0,N,5):
            A=s.probe(chi[j],0,-1);S,_,S2=s.S012(A,-1)
            HA=s.H@A-A@s.H
            At=s.evo(A,0.5);St=s.S012(At,-1)
            out.append([s.Eb-s.e[0],s.eps(A),S2/S,np.linalg.norm(HA)**2,St[0]/S,St[2]/S])
    return np.mean(out,0)
print('Part 1. beta fixed; J^2 per Majorana =1.  columns: E-Egs, eps, pull S\'\'(0)/S(0), <w^2>, S(.5)/S0, S\'\'(.5)/S0')
for kind in('SYK4','MIX','COM4','SYK2'):
    for b in(0.,1.,3.): print(kind,b,np.round(avg(kind,b),3),flush=True)
