"""Referee 1. Reads the lines printed by referee-1-web.cpp (files 'rho:path,path' as arguments): web-to-web scatter of links and G4
(window 10-40) in flat space, against the exact lower bound for links from referee-1-lower.py."""
import sys,numpy as np,importlib.util
sp=importlib.util.spec_from_file_location('low',__file__.replace('-web','-lower')); L=importlib.util.module_from_spec(sp); sp.loader.exec_module(L)
om=np.concatenate([np.linspace(0,6,25),np.linspace(6.5,60,80)]); m=np.array([L.m1(o) for o in om])
def low(a,rho): # J=1 on aT<L<T with rho T^4 = rho
    h=abs((1-a**(1-1j*om))/(1-1j*om) if a else 1/(1-1j*om))**2; I=np.trapezoid(h*m,om)/np.pi+.6267*((1-a**2)/2-np.trapezoid(h,om)/np.pi)
    return np.sqrt(4*np.pi*I*.5*np.sqrt(24/np.pi/rho)/(24*np.pi**2))/((1-a*a)/2)
for arg in sys.argv[1:]:
    rho,fs=arg.split(':'); rho=float(rho); d=[]
    for f in fs.split(','):
        for l in open(f):
            v=l.split()
            if len(v)==8: d.append([float(x) for x in v])
    d=np.array(d); n=len(d); sd=d.std(0,ddof=1); g=np.random.default_rng(0)
    b=[]
    for _ in range(400): e=d[g.integers(0,n,n)]; b.append(e[:,4:].std(0)/e[:,:4].std(0))
    er=np.std(b,0)
    for q,(nm,a,k) in enumerate([('whole, T',0,1),('whole, T/2',0,1/16),('whole, T/4',0,1/256),('far quarter',.75,1)]):
        print('rho T^4=%8.2g %-12s webs %4d | links mean %.3f scatter %.4f (lower bound, dense limit %.4f) | G4 mean %.3f+-%.3f scatter %.3f | ratio %.1f +- %.1f'%(rho*k,nm,n,d[:,q].mean(),sd[q],low(a,rho*k),d[:,4+q].mean(),sd[4+q]/n**.5,sd[4+q],sd[4+q]/sd[q],er[q]))
