"""Fredholm determinant of compact BCC boundary operator relative to line."""
import numpy as np
from numpy import pi
from check_twist import correction

def relative_factor(T,W,a,N,wall,order=160):
    _,_,B=correction(T,W,a,N,order,wall)
    d=np.sqrt(pi/2*np.arange(1,N+1))
    M=np.eye(N)+B/d[:,None]/d[None,:]
    sign,logdet=np.linalg.slogdet(M)
    assert sign==1
    return np.exp(-logdet/2)

for wall in ['D','N']:
    for a in [.4,.6]:
        f=[relative_factor(2,1,a,n,wall) for n in [8,16,32,48]]
        independent=relative_factor(2,1,a,48,wall,100)
        assert abs(f[-1]-f[-2])<1e-12
        assert abs(f[-1]-independent)<1e-12
        print(wall,'Narc',2*a,'ratio',f,'four ND',f[-1]**4)
    for a in [.01,.005]:
        f=relative_factor(2,1,a,16,wall)
        print('collapse',wall,a,f)
        assert abs(f-1)<5e-5
    f=relative_factor(100,100,.4,16,wall)
    assert abs(f-1)<1e-4
# Long open cylinder D spectator exact disk conformal benchmark
for a in [.2,.4,.8]:
    f=relative_factor(60,1,a,48,'D')
    expected=(pi*a/np.sinh(pi*a))**(1/8)
    print('D spectator long strip determinant',a,f,expected)
    assert abs(f-expected)<1e-12
print('relative Fredholm determinant and four real ND factors passed')
