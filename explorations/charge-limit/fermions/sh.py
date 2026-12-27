import ctypes,os,numpy as np
from scipy.optimize import brentq
L=ctypes.CDLL(os.path.join(os.path.dirname(os.path.abspath(__file__)),'libsh.so')); d=ctypes.c_double; pd=ctypes.POINTER(d)
L.shoot.argtypes=[d]*6+[pd,pd,ctypes.c_int,ctypes.POINTER(ctypes.c_int)]
K=['dcb','a','K0','Kmax','xK','ymax','xedge','xx','xend','rho']
def shoot(y0,b0,Bq,h,rtol=1e-10,xmax=60,prof=False):
    o=(d*10)(); n=ctypes.c_int(0)
    if prof:
        p=(d*(10*40000))(); f=L.shoot(y0,b0,Bq,h,rtol,xmax,o,p,40000,ctypes.byref(n))
    else: f=L.shoot(y0,b0,Bq,h,rtol,xmax,o,None,0,ctypes.byref(n))
    r=dict(zip(K,o)); r['flag']=f; r['y0']=y0; r['b0']=b0
    if prof: r['prof']=np.array(p[:10*n.value]).reshape(-1,10)
    return r
