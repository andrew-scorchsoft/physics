import numpy as np
from vec import runv
from multiprocessing import Pool
def j(a):
    u1,mode=a
    J1,g,J2=np.meshgrid(np.geomspace(.02,8,24),np.linspace(.03,5,30),np.geomspace(.02,8,20),indexing='ij');J1,g,J2=[q.ravel() for q in(J1,g,J2)]
    n=len(g);U=np.stack([np.full(n,-3.),np.full(n,u1),u1+g,u1+g+8],1);JJ=np.stack([J1,J2,0*J1],1)
    b=runv(0*JJ,JJ,mode,U,150);i=b.argmax();return b[i],u1,J1[i],g[i],J2[i]
if __name__=='__main__':
    for mode in('fast','slow'):
        with Pool() as P: R=P.map(j,[(u,mode) for u in np.linspace(-2.8,1.85,32)])
        for r in sorted(R)[-3:]: print(mode,*[float(np.round(v,6)) for v in r])
