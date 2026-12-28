import importlib.util,numpy as np
def imp(n,f):
    sp=importlib.util.spec_from_file_location(n,f);m=importlib.util.module_from_spec(sp);sp.loader.exec_module(m);return m
bt=imp("bt","blind-thin.py");bk=imp("bk","blind-thick.py");c=bt.Cosmo(.315)
for z in (1,2):
    D=c.dist(z)
    for S in (.003,.03):
        A,R=bk.geom(c.a,-D,0.,S*D*D); l=float(c.a(np.array([-D]))[0])/np.sqrt(A); print("fixed-thickness z=%g S=%g link %.5f rule %.5f"%(z,S,l,l*(bk.C0+bk.C@R)))
print("k=2.3",bt.planewave(2.3)[:2])
