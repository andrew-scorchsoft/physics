import os
os.environ['OMP_NUM_THREADS']='1'
import ctypes,numpy as np
L=ctypes.CDLL(os.path.join(os.path.dirname(os.path.abspath(__file__)),'ode.so'))
d=ctypes.c_double;P=ctypes.POINTER(d)
L.shoot.argtypes=[d,d,d,d,d,d,P,P,ctypes.c_int]
L.grid.argtypes=[ctypes.c_int,P,P,d,d,d,d,P]
p=lambda a:a.ctypes.data_as(P)
def shoot(R0,A0,x,b,rtol=1e-10,sm=14.,traj=False):
    o=np.zeros(16)
    if traj:
        t=np.zeros((60000,9));L.shoot(R0,A0,x,b,rtol,sm,p(o),p(t),60000);return o,t[:int(o[6])]
    L.shoot(R0,A0,x,b,rtol,sm,p(o),None,0);return o
def grid(R0,A0,x,b,rtol=1e-9,sm=12.):
    R0=np.ascontiguousarray(R0,float).ravel();A0=np.ascontiguousarray(A0,float).ravel()
    o=np.zeros((R0.size,16));L.grid(R0.size,p(R0),p(A0),x,b,rtol,sm,p(o));return o
L.dust.argtypes=[d,d,d,d,d,P,P,ctypes.c_int]
def dust(R0,x,y1,rtol=1e-10,sm=12.,traj=False):
    o=np.zeros(16)
    if traj:
        t=np.zeros((60000,9));L.dust(R0,x,y1,rtol,sm,p(o),p(t),60000);return o,t[:int(o[6])]
    L.dust(R0,x,y1,rtol,sm,p(o),None,0);return o
