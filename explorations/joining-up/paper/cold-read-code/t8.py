import numpy as np,io,contextlib
with contextlib.redirect_stdout(io.StringIO()):
    exec(open('t7.py').read())
# optical/UV sky FROM MEMORY, E^2N in keV/cm2/s/sr (1 nW/m2/sr = 624): COB 2-3 eV ~ 10-30 nW; FUV 8 eV total diffuse high latitude ~ 300-1000 ph/(cm2 s sr A)
# UNIT NOTE: 1 nW/m2/sr = 624 keV/cm2/s/sr, so optical/UV sky ~ 4e3-2e4 in these units
fuv=lambda ph,lam:ph*lam*12398/lam/1e3
print('FUV 300,1000 units at 1530A in keV/cm2/s/sr',fuv(300,1530),fuv(1000,1530),' COB 10,30 nW:',6240,18700)
for a in(.65e-9,1e-9,1.5e-9,2e-9,3e-9):
  for path in(100,2000):
    E,F=glow(a,.1,path);print('a nm',a*1e9,'path Mpc',path,{e:float('%.3g'%np.interp(e,E,F)) for e in(1,2,3,5,8,10,13,100,250,500,1000)})
# independent MC check of E^2N at 8 eV for a=.65nm: sample P uniformly, decay isotropically
rng=np.random.default_rng(5);n=20_000_000;K=400.
A=.65e-9/hc;k=K*rng.random(n);E=K*rng.random(n);ok=E>k;k=k[ok];E=E[ok]
g=((1-1j*A*np.sqrt(E**2/.01-k**2))*(1-1j*A*np.sqrt(E**2-k**2)))**-8
s=E**2-k**2;w=G*s*(abs(g)+g.imag)*4*np.pi*k**2/(2*np.pi)**4*K*K/n
om=.5*(E+k*(2*rng.random(k.size)-1));ph=[]
for c in(8,34):
    sel=abs(np.log(om/c))<.05;print('MC E2N at',c,(2*w[sel]*om[sel]).sum()/.1*(1/197.327e-7)**3/hb*2000*Mpc/4/np.pi/1e3,'grid',np.interp(c,*glow(.65e-9,.1,2000)))
# where does the 52um/100Mpc glow touch the sky, in photon energy?
