"""ctypes wrapper for love.cpp. Builds the library into a temporary folder on first use."""
import ctypes,os,subprocess,tempfile,numpy as np
_h=os.path.dirname(os.path.abspath(__file__)); _d=os.path.join(tempfile.gettempdir(),'tidal_love_%d'%os.getuid()); os.makedirs(_d,exist_ok=True)
_so=os.path.join(_d,'love.so'); _src=os.path.join(_h,'love.cpp')
if not os.path.exists(_so) or os.path.getmtime(_so)<os.path.getmtime(_src): subprocess.check_call(['g++','-O3','-march=native','-shared','-fPIC','-o',_so,_src])
_l=ctypes.CDLL(_so); _D=ctypes.POINTER(ctypes.c_double)
_l.star.argtypes=[ctypes.c_int,_D,_D,_D,ctypes.c_double,ctypes.c_double,_D]; _l.star.restype=ctypes.c_int
_l.lam_from.argtypes=[ctypes.c_double]*2; _l.lam_from.restype=ctypes.c_double
def set_slow(on): _l.set_slow(int(on))   # stability rule used from now on: slow or fast phase conversion
def star(p,e,k,pc,tol=1e-9):
    """Layers from the surface inwards. Returns dict or None. Units G=c=1."""
    a=[np.ascontiguousarray(x,dtype=float) for x in (p,e,k)]; o=np.zeros(9)
    if _l.star(len(a[0]),*[x.ctypes.data_as(_D) for x in a],pc,tol,o.ctypes.data_as(_D)): return None
    return dict(M=o[0],R=o[1],C=o[2],k2=o[3],L=o[4],ok=o[5]>0,h=o[6],y=o[7],X=o[8])
lam=_l.lam_from
def linear(s,q,tol=1e-10): return star([0.],[1.],[1/s],q,tol)   # p=s(eps-1), central pressure q
def qmax(s):
    a,b=1e-3,20*s
    for _ in range(60):
        m=.5*(a+b); r=linear(s,m)
        if r and r['ok']: a=m
        else: b=m
    return a
