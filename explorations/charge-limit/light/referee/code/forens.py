from sol import *
from scipy.interpolate import CubicSpline
A=[9.2,9.4,9.5,9.6,9.7,9.8,9.9,10.0,10.5];V=[load(f'rw_a{b}') for b in A];O=[float(v[0][6].reshape(37,91)[-1,0]) for v in V];f=CubicSpline(A,O)
np.savez(BASE+'/state/Otrue',a=A,O=O)
d=np.loadtxt(BASE+'/state/Opub.dat');d=d[np.argsort(d[:,0])];d=d[d[:,0]>9.25]
for x,o in d[::3]: print(f"{x:.4f} {o:.4f} {o-f(x)-.0004:+.4f}")
