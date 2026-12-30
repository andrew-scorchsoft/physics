"""actual integer fluxes: best homogeneous approximants vs shifted (inhomogeneous) ones; full dS solve."""
import numpy as np, wall
for pt,b,sl,C in (('p1',0.0908,None,0.163258667),('p2',0.10835,None,0.170936828)):
    x0,nu,sg=wall.P0[pt]; nu=abs(nu); sl=C/b
    def show(q,p,tag):
        d=p-nu*q; ep=-sl*d/q
        x=wall.vac(p/q,sg,np.array(x0)); epr=1-1/wall.rho(x,p/q,sg)
        g=epr+C/q
        r=wall.ds_bubble(pt,q,dn=d,epsguess=max(g,1e-7)) if g>0 else (None,float('nan'))
        print(pt,tag,'n1,|n2|=',p,q,' eps_probe=%.3e'%epr,' N^2*eps_probe=%.3f'%(epr*q*q),' | eps_true=%.3e'%r[1],'N*eps_true=%.4f N^2*eps_true=%.3f'%(q*r[1],q*q*r[1]),'ok',r[0],flush=True)
    H=[(q,round(nu*q)) for q in range(200,400)]
    h=min(H,key=lambda t: 1e9 if t[1]-nu*t[0]>0 else -(t[1]-nu*t[0])*t[0]); show(*h,'homogeneous ')
    s=sorted(((b-(p-nu*q))*q,q,p) for q in range(200,400) for p in (int(np.floor(nu*q+b)),))
    s=[t for t in s if t[0]>0.2][:2]
    for X,q,p in s: show(q,p,'shifted X=%.2f'%X)
