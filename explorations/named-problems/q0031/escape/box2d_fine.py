"""Exact columns of box2d.py on finer grids. The referee found h = 0.1 too coarse for small boxes.
Usage: python box2d_fine.py V R h"""
import sys
from box2d import *
V,R,h=map(float,sys.argv[1:]); T=43
g=green(R,V,h,T); m=M(g,V,h,T).mean(1); p=int(round(1/h))
print(f"V={V:g} R={R:g} h={h:g}  t=5,10,20,40:",*[f"{m[int(round((a-2.5)*p)):int(round((a+2.5)*p))].mean():.3g}" for a in (5,10,20,40)],flush=True)
