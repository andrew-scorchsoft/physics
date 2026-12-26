"""Exact rational zeros of the K residue (even tides, electric hole) at 70 values of l. Used with the degree bound in PROOF.md."""
from static_check import *
import time; t=time.time(); f=OPS['tower n=2']; g=background(f); n=0
for l in map(Fr,range(2,72)):
    Ur,Us,Vr,Vs=mode(l,l-1),mode(l,-l),mode(l,l+1),mode(l,-l-2)
    for r,s,a,b in ((Ur,Us,l-1,-l),(Vr,Vs,l+1,-l-2),(Ur,Vs,l-1,-l-2)): assert residue(l,f,g,r,s,a,b)==0; n+=1
print(n,'exact zeros in',round(time.time()-t),'s')
