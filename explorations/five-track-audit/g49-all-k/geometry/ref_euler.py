from ref_refgeo import *
lib=ctypes.CDLL('./dp.so')
def mixdet(R):
    n=R.shape[0];R=np.ascontiguousarray(R,dtype=complex);o=np.zeros(1,complex)
    lib.mixdet(n,R.ctypes.data_as(ctypes.c_void_p),o.ctypes.data_as(ctypes.c_void_p));return o[0]
def density(q,mode='R'):
    F,T1,T2,H,L=curv(solve(q));R={'R':F+T1-T2,'noF':T1-T2,'noT2':F+T1,'badsign':F+T1+T2}[mode]
    d=mixdet(R)/np.pi**R.shape[0];return d.real
