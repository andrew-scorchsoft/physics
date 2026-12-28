import ctypes as C, numpy as np, os
H=os.path.dirname(os.path.abspath(__file__)); dp=C.POINTER(C.c_double)
class Lib:
    def __init__(s,n):
        L=s.L=C.CDLL(H+'/'+n); d=C.c_double;i=C.c_int
        L.setp.argtypes=[C.c_char_p,C.c_char_p,d]; L.cls.argtypes=[d,d]; L.traj.argtypes=[d,d,d,dp,i]
        L.edgecls.argtypes=[d,d,d,i,dp]; L.triple.argtypes=[d,d,d,d,i,dp]
    def setp(s,D,x,tol): s.L.setp(str(D).encode(),str(x).encode(),tol)
    def cls(s,p,u): return s.L.cls(p,u)
    def edge(s,p,a,b,it):
        o=(C.c_double*1)(); c=s.L.edgecls(p,a,b,it,o); return c,o[0]
    def triple(s,pa,pb,a,b,it):
        o=(C.c_double*12)(); s.L.triple(pa,pb,a,b,it,o); return list(o)
    def traj(s,p,u,du=0.,n=4000):
        r=np.zeros(8*n); k=s.L.traj(p,u,du,r.ctypes.data_as(dp),n); return r[:8*k].reshape(k,8)
D_=Lib('libd.so'); Q_=Lib('libq.so')
def rth(o): return o[4]
def cmap(D,x,ps,us,tol=1e-10):
    D_.setp(D,x,tol); return np.array([[D_.cls(p,u*D) for u in us] for p in ps])
def show(M,ps):
    for p,r in zip(ps,M): print("%9.5f "%p+''.join({1:'+',-1:'-',0:'c'}[v] for v in r))
if __name__=='__main__':
    import sys
    D,x=sys.argv[1:3]; ps=np.linspace(*[float(v) for v in sys.argv[3:5]],int(sys.argv[5])); us=np.linspace(float(sys.argv[6]),float(sys.argv[7]),110)
    show(cmap(float(D),x,ps,us),ps)
