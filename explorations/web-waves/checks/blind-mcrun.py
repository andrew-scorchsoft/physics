"""Prepares tables and runs blind-mc (direct sprinkling); compares with quadrature."""
import importlib.util,subprocess,sys,numpy as np
from concurrent.futures import ThreadPoolExecutor
def imp(n,f):
    sp=importlib.util.spec_from_file_location(n,f);m=importlib.util.module_from_spec(sp);sp.loader.exec_module(m);return m
bt=imp("bt","blind-thin.py");bk=imp("bk","blind-thick.py")
def tab(fn,af,e0,e1,n=200001):
    e=np.linspace(e0,e1,n); open(fn,"w").write("%d %.17g %.17g\n"%(n,e0,e1)+"\n".join("%.12g"%x for x in af(e)))
c=bt.Cosmo(.315); tab("lcdm.tab",c.a,-2.88,.55); tab("ds.tab",lambda e:1/(1-e),-6,.5); tab("flat.tab",lambda e:1+0*e,-6,.5)
N=int(float(sys.argv[1])); jobs=[]
def add(name,t,af,D,T0,conv,n0,n1,seed):
    if T0:
        smax=min(2.85**2-D*D,2.5*D*D,4.) if conv=='r' else .97*D*D
        cv=bk.curve(af,D,smax,conv); L,Rr=bk.strength(cv,24*60/np.pi/T0**4,n0,n1,smax); s60=np.sqrt(24*60/np.pi/(24*60/np.pi/T0**4)); A=cv(0.)[1]
        name+=" A(sig60)/A0=%.3f"%(cv(s60)[1]/A)
    else:
        f=lambda u:af(np.asarray(u)*D-D); L,Rr,_=bt.frw(f); A=(float(af(np.array([-D]))[0])/L)**2
    jobs.append((name,L,Rr,["./blind-mc","frw",t,repr(D),str(T0),conv,str(n0),str(n1),repr(float(A)),str(N),str(seed)]))
one=lambda e:np.ones_like(np.asarray(e,float)); ds=lambda e:1/(1-np.asarray(e,float))
add("flat 40-80","flat.tab",one,1.,0,'r',40,80,1)
for i,z in enumerate((.5,1,2,3,5)): add("LCDM z=%g 40-80 thin"%z,"lcdm.tab",c.a,c.dist(z),0,'r',40,80,10+i)
for i,z in enumerate((1,2,5)): add("LCDM z=%g 20-40 thin"%z,"lcdm.tab",c.a,c.dist(z),0,'r',20,40,20+i)
add("de Sitter z=2 40-80 thin","ds.tab",ds,2.,0,'r',40,80,30)
for k,s in((1.,31),(1.8,32)):
    L,Rr,_=bt.planewave(k);A=1/(np.sqrt(k/np.sin(k)*k/np.sinh(k))*L)**2
    for n0,n1 in((40,80),(20,40)): jobs.append(("plane wave k=%g %d-%d"%(k,n0,n1),L,Rr,["./blind-mc","pw",str(k),str(n0),str(n1),repr(float(A)),str(N),str(s+n0)]))
add("LCDM z=1 T0=.3 conv r 40-80","lcdm.tab",c.a,c.dist(1),.3,'r',40,80,40)
add("LCDM z=1 T0=.3 conv t 40-80","lcdm.tab",c.a,c.dist(1),.3,'t',40,80,41)
add("LCDM z=2 T0=.4 conv r 40-80","lcdm.tab",c.a,c.dist(2),.4,'r',40,80,42)
add("LCDM z=2 T0=.4 conv r 20-40","lcdm.tab",c.a,c.dist(2),.4,'r',20,40,43)
def run(j): return j,subprocess.run(j[3],capture_output=True,text=True)
with ThreadPoolExecutor(int(sys.argv[2])) as ex:
    for j,o in ex.map(run,jobs): print("%-48s exact: link %.5f rule %.5f | sprinkled: %s%s"%(j[0],j[1],j[2],o.stdout.strip(),o.stderr),flush=True)
