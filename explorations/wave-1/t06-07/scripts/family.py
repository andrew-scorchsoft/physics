"""The family L_f = (1/2) f'(S) tr(W+W+) + f''(S) F+W+W+F+ - 2 f(S) Sbar, f=S^n, with BOTH n and l random elements of F_p."""
import random
from tides import *
def run(primes=PRIMES[:3],trials=2,seed=1):
    random.seed(seed); lib=build(); lib.set_n.argtypes=[ctypes.c_uint64]; ok=True
    for p in primes:
        for n in [2]+[random.randrange(p) for _ in range(trials)]:
            lib.set_n(n); c=Calc(p,4); l=random.randrange(100,p-100)
            z=[c.resf(l,(a,A),(b,B),['TOWER'])['TOWER'] for a in 'eo' for b in 'eo' for A,B in (('Ur','Us'),('Vr','Vs'),('Ur','Vs'))]
            z+=[c.resf(1,(a,'Vr'),(b,'Vs'),['TOWER'])['TOWER'] for a in 'eo' for b in 'eo']
            ctl=c.resf(l,('e','Ur'),('e','Vs'),['FWWF'])['FWWF']; ok&=not any(z) and ctl!=0
            print(f'p={p} n={n} l={l}: all {len(z)} residues zero: {not any(z)}; control term nonzero: {ctl!=0}')
    # l=2 even mode has exponent 1: check there is no 1/y tidal term either
    for p in primes:
        for n in (2,3): lib.set_n(n); c=Calc(p,4); r=[leading_response(c,2,'TOWER',a) for a in 'eo']; ok&=all(x[0]==0 and x[1] for x in r)
    print('l=2 tide: leading equations solvable with H0=H2:',ok); return ok
if __name__=='__main__': run()
