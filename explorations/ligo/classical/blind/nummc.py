from numcheck import *
t=time.time(); av=1-.75*Rb/xi
for kT in map(float,__import__("sys").argv[1:]):
    r,e=mc(kT); print("random potential kT",kT,"V=%.4f +- %.4f"%(r,e),"expected %.4f"%(2*grat(M,v)[1]/grat(M,v)[0]*np.exp(-kT*av)),time.time()-t,flush=True)
