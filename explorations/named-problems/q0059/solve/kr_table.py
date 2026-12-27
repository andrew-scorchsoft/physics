"""Labelled three-layer sum at Kleitman-Rothschild shape (n/4,n/2,n/4), log2|W|, against
the published reduction to |1+z|^(n^2/4), and against the number of terms 2^(n^2/4)."""
import subprocess, sys
from math import log2, cos, pi
BIN='./three'  # build first: g++ -O3 -o three three.cpp
def W(be,mode,a,b,c):
    o=subprocess.run([BIN,str(be),str(mode),str(b),str(c),str(a)],capture_output=True,text=True).stdout.strip().split('\n')[-1].split()
    return abs(complex(float(o[1]),float(o[2]))),float(o[3])
if __name__=="__main__":
    print("full action; columns: free posets (n=8,12,16) | Promel layers (8,12,16) | link action free, Promel at 16 | published 16")
    for be in (0.34,0.36,0.38,0.40,0.42,0.44,0.46,0.48,0.50,0.52,0.54,0.56,0.58,0.60,0.62,0.64,0.66):
        L=lambda x: "%7.1f"%(log2(x) if x>0 else -99)
        row=[L(W(be,m,k,2*k,k)[0]) for m in (0,1) for k in (2,3,4)]+[L(W(be,m,4,8,4)[0]) for m in (10,11)]
        print("%.2f"%be,*row[:3],"|",*row[3:6],"|",*row[6:],"| %7.1f  (count 64)"%(64*log2(abs(2*cos(be*pi))+1e-30)),flush=True)
