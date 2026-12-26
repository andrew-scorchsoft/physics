from ref6 import *
import itertools
def rat(x):
    for d in range(1,200):
        n=x*d%P
        if n<2000:return f"{n}/{d}" if d>1 else str(n)
        if P-n<2000:return f"-{P-n}/{d}" if d>1 else str(-(P-n))
    return '?'
