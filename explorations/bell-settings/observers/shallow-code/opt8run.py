import numpy as np, sys
from scipy.optimize import minimize
from opt8 import *
rng=np.random.default_rng(int(sys.argv[1])); which=int(sys.argv[2])
xi=np.array([0.5,0,0]); xip=np.array([0,0,0.5])
for rep in range(2):
    p0=rng.normal(size=16*len(gates))*(0.5 if rep==0 else 0.05)
    f=lambda p: evaluate(build(p),xi,xip)[which]
    r=minimize(f,p0,method="Powell",options={"maxfev":1500,"xtol":1e-3,"ftol":1e-4})
    s,ra=evaluate(build(r.x),xi,xip)
    print("objective",["slack","ratio"][which],"rep",rep,"min E_Z delta/t",ra,"min slack of averaged (5)",s,flush=True)
