import numpy as np
from r1_attack_lib import gen
from r2_every_tick import unpack
def ticks(E,Ls):
    d=len(E);ev=np.linalg.eigvals(gen(np.diag(E).astype(complex),Ls))
    w=np.sort([a-b for i,a in enumerate(E) for b in E[:i]]);n=len(w)
    z=ev[np.argsort(ev.imag)][-n:]
    return w,z.imag,-z.real
