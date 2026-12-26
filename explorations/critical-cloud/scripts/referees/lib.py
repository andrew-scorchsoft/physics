import numpy as np, ctypes, os
_l=ctypes.CDLL(os.path.join(os.path.dirname(os.path.abspath(__file__)),'cloud.so'))
D=ctypes.POINTER(ctypes.c_double)
p=lambda a:a.ctypes.data_as(D)
def batch(J,dh,cb,ca=None,slow=0,delta=0.02,dip=0.05):
    A=[np.ascontiguousarray(np.atleast_2d(x),dtype=float) for x in (J,dh,cb,cb if ca is None else ca)]
    N,K=A[0].shape; out=np.zeros((N,12))
    _l.batch(N,K,*[p(a) for a in A],slow,ctypes.c_double(delta),ctypes.c_double(dip),p(out)); return out
def dump(J,dh,cb,ca=None,slow=0,delta=0.02,dip=0.05,maxd=400000):
    A=[np.ascontiguousarray(x,dtype=float) for x in (J,dh,cb,cb if ca is None else ca)]
    out=np.zeros(12);d=np.zeros((maxd,6))
    n=_l.cloud(len(A[0]),*[p(a) for a in A],slow,ctypes.c_double(delta),ctypes.c_double(dip),p(out),p(d),maxd); return out,d[:n]
