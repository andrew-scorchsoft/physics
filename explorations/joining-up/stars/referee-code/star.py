"""Wrapper for star.c, with checks against known answers."""
import ctypes, numpy as np, os, subprocess, tempfile
_h=os.path.dirname(os.path.abspath(__file__)); _so=os.path.join(tempfile.gettempdir(),'referee_star.so')
if not os.path.exists(_so) or os.path.getmtime(_so)<os.path.getmtime(_h+'/star.c'):
    subprocess.check_call(['gcc','-O3','-shared','-fPIC',_h+'/star.c','-o',_so,'-lm'])
_l=ctypes.CDLL(_so); D=ctypes.POINTER(ctypes.c_double)
_l.star.argtypes=[ctypes.c_int,D,D,D,ctypes.c_double,ctypes.c_int,D]
def star(p,J,S,cap=3.,sub=8):
    p,J,S=[np.ascontiguousarray(x,float) for x in(p,J,S)]; o=np.zeros(8)
    e=_l.star(len(J),*[x.ctypes.data_as(D) for x in(p,J,S)],cap,sub,o.ctypes.data_as(D))
    return None if e else dict(zip(['C','M','R','dN','xi','dM','nodes','pe'],o))
def linear(ec_over_pc_s0,cap=3.,c2=1.,sub=200):
    "eps = s0 + p/c2, central pressure 1"
    return star([0,1],[ec_over_pc_s0],[1/c2-1],cap,sub)
if __name__=='__main__':
    from scipy.optimize import brentq
    for c2,lo,hi in((1.,.2,3),(1/3,.1,3)):
        s=brentq(lambda s:linear(s,0,c2)['dM'],lo,hi); a=linear(s,0,c2)
        print('no trace cap, c2=%.4f: eps0/pc at max mass %.6f'%(c2,s),a)   # known .35419, .2710
    print('step halving',linear(s,0,c2,100)['C']-linear(s,0,c2,400)['C'])
    print('eps0/pc, C, dM, dN, max xi: eps=eps0+p lifted to 3p')
    for s in(2.5,2.2,2.05,2.,1.95,1.9,1.8,1.6,1.4,1.2,1.,.8,.6): a=linear(s); print(s,*['%.6f'%a[k] for k in('C','dM','dN','xi','pe')])
