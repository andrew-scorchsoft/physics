"""Generic points, permutation images, vanishing-flux and coincident-alpha points; maximum of the lowest mass."""
from points import *
from scan import trace, low, flux
from scipy.optimize import minimize_scalar
on=lambda s1,g: mp.findroot(lambda y:Sig(mp.mpf(s1),y)*1e3,g)
e1=report('generic triangle s1=3',mp.mpf(3),on(3,1.4537))[0]; s2=on(3,1.4537)
report('  its (123) image',s2/3,mp.mpf(1)/3)
report('generic boomerang s1=7',mp.mpf(7),on(7,2.82)); singlet_check(mp.mpf(7),on(7,2.82))
def zero(k,g,nm):
    def F(x,y): 
        q=qvals([1/x,1/y,mp.mpf(1)]); return [q[0]*0+(q[2]*q[2]-q[0]*q[1])*0+q[k], q[2]]
    x,y=mp.findroot(F,g); 
    try: f1,f2=(mp.sqrt(qvals([1/x,1/y,mp.mpf(1)])[0]),0) if k==1 else (0,mp.sqrt(qvals([1/x,1/y,mp.mpf(1)])[1]))
    except Exception: raise
    Fl=Flag(float(x),float(y),f1f2=(float(f1),float(f2))); Q=Quad(Fl); ev=Q.physical()*Fl.L2
    print(f'\n== {nm}: s=({mp.nstr(x,15)},{mp.nstr(y,15)}) Sigma={mp.nstr(Sig(x,y),2)} f=({Fl.f1:.6f},{Fl.f2:.6f}) Einstein {Fl.einst:.1e} n={len(ev)} rank={Q.rg} minK={Q.kphys.min():.6f}\n  ',ev)
zero(1,(mp.mpf('3.2'),mp.mpf('6.6')) if False else (2.4433,12.8044),'boomerang tip, f2=0')
zero(1,(1.0,5.7944),'triangle tip, f2=0')
x=mp.findroot(lambda x:Sig(x,x)*1e3,(4.6,4.65),solver='anderson'); f=mp.sqrt(qvals([1/x,1/x,mp.mpf(1)])[0])
Fl=Flag(float(x),float(x),f1f2=(float(f),-float(f))); Q=Quad(Fl); ev=Q.physical()*Fl.L2
print('\n== boomerang diagonal f1+f2=0: s=',mp.nstr(x,15),'Einstein',Fl.einst,'n',len(ev),'rank',Q.rg,'\n  ',ev)
def lo(s1):
    y=float(on(s1,1.38)); return low(s1,y)[0][0]
r=minimize_scalar(lambda x:-lo(x),bounds=(3.05,3.35),method='bounded',options=dict(xatol=1e-7)); print('\nmax of the lowest 8 mass on the triangle: %.9f at s1=%.6f s2=%.6f'%(-r.fun,r.x,float(on(r.x,1.38))))
from scipy.optimize import brentq
