"""Referee's own EOS builder and wrapper round referee_star.c (written blind to the authors' code).
Densities in MeV/fm3. EOS = optional SLy crust + one polytrope up to n_t, then (jump, s, width) segments."""
import ctypes as C, numpy as np, os, subprocess, tempfile
H=os.path.dirname(os.path.abspath(__file__))
so=os.path.join(os.environ.get("REFSO",tempfile.gettempdir()),"referee_star.so")
if not os.path.exists(so) or os.path.getmtime(so)<os.path.getmtime(H+"/referee_star.c"):
    subprocess.check_call(["gcc","-O3","-march=native","-ffast-math","-shared","-fPIC",H+"/referee_star.c","-o",so,"-lm"])
L=C.CDLL(so)
class P(C.Structure): _fields_=[("type",C.c_int)]+[(k,C.c_double) for k in ("h0","h1","a","b","c","d")]
MEV=1.32379e-6      # MeV/fm3 -> km^-2
GCC=7.42592e-19     # g/cm3 -> km^-2
NSAT=0.16*1.66054e-24*1e39*GCC   # rest-mass density at 0.16 fm^-3
MS=1.476625038
def crust(logp1=34.384,G1=3.005,nt=1.0,npoly=None):
    """returns pieces, h_t, p_t, e_t at nt*n_sat"""
    G=[1.58425,1.28733,0.62223,1.35692]; K=[6.80110e-9,1.06186e-6,5.32697e1,3.99874e-8]
    rd=[2.44034e7,3.78358e11,2.62780e12]
    p1=10**logp1/2.99792458e10**2; r1=10**14.7
    K1=p1/r1**G1; rc=(K1/K[3])**(1/(G[3]-G1))
    G=G+[G1];K=K+[K1];rd=[0]+rd+[rc]; a=0.;ps=[]
    Hh=lambda r,k,g,a:1+a+g/(g-1)*k*r**(g-1)
    for i in range(5):
        if i: 
            r=rd[i];e=(1+a)*r+K[i-1]*r**G[i-1]/(G[i-1]-1); a=e/r-1-K[i]*r**(G[i]-1)/(G[i]-1)
        h0=0. if i==0 else np.log(Hh(rd[i],K[i],G[i],a))
        # convert: rho in km^-2 units: K' = K*GCC^(1-G)
        ps.append([0,h0,0,K[i]*GCC**(1-G[i]),G[i],a,1.0])
    r=nt*NSAT/GCC; p=K[4]*r**G1; e=(1+a)*r+p/(G1-1); h=np.log(Hh(r,K1,G1,a))
    if rc>r: raise ValueError("crust join above nt")
    return ps,h,p*GCC,e*GCC
def build(base,segs):
    """segs: list of (de [MeV/fm3], s, dp [MeV/fm3] width in pressure; last one ignored). base=None: self-bound, first de=surface density"""
    if base is None: ps,h,p,e=[],0.,0.,0.
    else: ps,h,p,e=base; ps=[list(x) for x in ps]
    for de,s,dp in segs:
        e=e+de*MEV; w=e+p
        ps.append([1,h,0,s,p,w,0]); k=1+1/s
        h=h+np.log(1+k*dp*MEV/w)/k; e=e+dp*MEV/s; p=p+dp*MEV
    arr=(P*len(ps))(*[P(int(q[0]),*q[1:]) for q in ps]); return arr
def seq(arr,hc,ns=60):
    hc=np.ascontiguousarray(hc,float); o=np.empty((len(hc),6))
    L.seq(len(arr),arr,len(hc),hc.ctypes.data_as(C.POINTER(C.c_double)),ns,o.ctypes.data_as(C.POINTER(C.c_double))); return o
