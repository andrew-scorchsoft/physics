"""Referee 2: EOS builder and star wrapper. Own code; Read et al. table values retyped and checked against the paper."""
import ctypes,numpy as np,os,subprocess,tempfile
from math import log,exp,sqrt,log1p,expm1
SO=os.path.join(tempfile.gettempdir(),'tidal_referee2_%d.so'%os.getuid())
if not os.path.exists(SO): subprocess.check_call(['g++','-O3','-march=native','-shared','-fPIC','-o',SO,os.path.join(os.path.dirname(os.path.abspath(__file__)),'referee2_star.cpp')])
L=ctypes.CDLL(SO); dp=ctypes.POINTER(ctypes.c_double); L.star.argtypes=[ctypes.c_int,dp,ctypes.c_double,ctypes.c_double,ctypes.c_int,ctypes.c_int,dp]
G=6.6743e-8;c=2.99792458e10;KM=c/sqrt(G*1e15)/1e5;MU=KM/1.476625; NS=.16*1.660539e-24*1e39/1e15 # nsat rest density
READ=dict(SLy=(34.384,3.005,2.988,2.851),AP4=(34.269,2.830,3.445,3.348),MPA1=(34.495,3.446,3.572,2.887),MS1=(34.858,3.224,3.033,1.325),WFF1=(34.031,2.519,3.791,3.660))
def hof(K,g,a,r): return log1p(a+K*g/(g-1)*r**(g-1))
def nuclear(model,rt):
    """pieces up to rest density rt (1e15 g/cc); returns pieces, h, e, p at the end"""
    lp,g1,g2,g3=READ[model]; u=1e15
    Kc=[6.80110e-9,1.06186e-6,5.32697e1,3.99874e-8];gc=[1.58425,1.28733,.62223,1.35692];rb=[2.44034e7,3.78358e11,2.62780e12]
    K1=10**lp/c**2/(10**14.7)**g1; r0=(Kc[3]/K1)**(1/(g1-gc[3])); K2=K1*(10**14.7)**(g1-g2);K3=K2*(1e15)**(g2-g3)
    Ks=[k*u**(g-1) for k,g in zip(Kc+[K1,K2,K3],gc+[g1,g2,g3])]; gs=gc+[g1,g2,g3]; rb=[x/u for x in rb+[r0,10**14.7,1e15]]+[1e9]
    out=[];a=0.;h=0.
    for i,(K,g) in enumerate(zip(Ks,gs)):
        if i:
            r=rb[i-1];Ko,go=Ks[i-1],gs[i-1]; e=(1+a)*r+Ko*r**go/(go-1); a=e/r-1-K*r**(g-1)/(g-1); h=hof(K,g,a,r)
        r=min(rb[i],rt); h1=hof(K,g,a,r); out.append([0,h,h1,K,g,a])
        if rb[i]>=rt: p=K*rt**g; return out,h1,(1+a)*rt+p/(g-1),p
class EOS:
    def __init__(S,model,nt): S.P,S.h,S.e,S.p=nuclear(model,nt*NS); S.P=[list(x) for x in S.P]; S.arr=None
    def copy(S): T=EOS.__new__(EOS);T.P=[list(x) for x in S.P];T.h,T.e,T.p=S.h,S.e,S.p;T.arr=None;return T
    def jump(S,de): S.e+=de; return S
    def css(S,s,p1=None,h1=None):
        w=S.e+S.p
        if h1 is None: h1=S.h+s/(1+s)*log(1+(p1-S.p)*(1+s)/s/w) if p1 else 50.
        S.P.append([1,S.h,h1,s,w,S.p])
        if h1<50: W=w*exp((h1-S.h)*(1+1/s)); S.p+=s/(1+s)*(W-w); S.e=W-S.p; S.h=h1
        S.arr=None; return S
    def star(S,hc,fast=1,N=60,om2=0.):
        if S.arr is None: S.arr=np.array(S.P,float).ravel()
        o=(ctypes.c_double*8)(); a=S.arr
        k=L.star(len(a)//6,a.ctypes.data_as(dp),hc,om2,fast,N,o)
        if k: return None
        return dict(M=o[0]*MU,R=o[1]*KM,k2=o[2],Lam=o[3],z=o[4],F=o[5],nodes=int(o[6]),p=o[7],ok=(o[6]==0 and o[5]>0))
