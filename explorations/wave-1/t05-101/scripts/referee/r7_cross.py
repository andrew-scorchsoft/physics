"""Cross-checks. (a) the nothing-sacrificed clock through the AUTHOR's generator. (b) looks along a steadily turning axis.
(c) numbers used in REFEREE.md."""
import numpy as np, sys, os
sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),".."));sys.dont_write_bytecode=True
from lib import modes
k2,p,q,r=.007,.8,.25,-1.256290668679861
g,f=modes(np.diag([0,0,1.]),[np.sqrt(k2)*np.array([[p,q,1],[q,r,0],[1,0,0]])])
for i in np.where(f>.5)[0]:print("(a) slowdown",1-f[i],"rate",g[i],"ratio",g[i]/np.sqrt(1-f[i]**2))
e=.01
for G in (.1,1,10,100):   # clock w=1 seen from the frame turning at 1-e: leftover rotation e, axis x fixed, y and z shrink at G
    l=np.linalg.eigvals(np.array([[0,-e],[e,-G]]));l=l[np.argmax(l.real)]
    print(f"(b) turning axis, G={G}: slowdown {e} exactly, rate {-l.real:.2e}, limit for steady looks {np.sqrt(2*e-e*e):.2e}, imag {l.imag:.1e}")
w=2*np.pi*429.228e12
for n,e,T in (("Skytree own fringes, 20 ms",21.18/429.228e12,.02),("118 s clock, Earth's full slowdown",6.96e-10,118),("author: Skytree slowdown with 118 s",21.18/429.228e12,118)):
    print("(c)",n,f"{T*w*np.sqrt(2*e):.2g}")
