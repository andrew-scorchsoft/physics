import numpy as np
from gnum import *; from family import solve
b0=np.array([float(x) for x in solve(4,{4:0})[0]]); V=np.array([float(x)-float(y) for x,y in zip(solve(4,{4:1})[0],b0)])
g3=lambda Z:G(Z,b0,-4)[0]; d=lambda Z:G(Z,V,-1/64)[0]
def newton(Z,w1,w2):
    f=lambda Z:w1*g3(Z)+w2*d(Z)
    for _ in range(40):
        e=1e-5; df=(f(Z+e)-f(Z-e))/2/e; dz=-f(Z)/df; dz*=min(1,.5/abs(dz)); Z+=dz
        if abs(dz)<1e-11: return Z
    return None
if __name__=="__main__":
    # start zeros at t=0 and at t=inf (D only)
    for (w1,w2) in ():
        zs=set()
        for x in np.arange(-150,150,7.): 
            for y in np.arange(.5,150,7.):
                try:Z=newton(x+1j*y,w1,w2)
                except Exception: Z=None
                if Z is not None and Z.imag>1e-6 and abs(Z)<400 and abs(Z)>.05: zs.add(complex(np.round(Z,5)))
        print("w",w1,w2,sorted(zs,key=abs)[:12])
    for dirn in (-1,1):
        Z=-25.384+3.795j; out=[]
        for th in dirn*np.linspace(0,np.pi/2,800):  # t=64 tan th
            Z2=newton(Z,np.cos(th),64*np.sin(th))
            if Z2 is None or Z2.imag<=1e-4: print("lost at t=",64*np.tan(th),Z2); break
            Z=Z2
            if len(out)==0 or abs(Z-out[-1][1])>1.5: out.append((float(64*np.tan(th)),complex(np.round(Z,3))))
            if dirn<0 and 64*np.tan(th)<-256: break
        print(dirn,out, "end",64*np.tan(th),Z)
