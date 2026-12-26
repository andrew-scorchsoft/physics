"""Labelled posets with exactly 3 levels, full 4D action, built from W(a,b,c) (three.cpp).
Strict class: every middle element has a bottom one below it, every top one has a middle one below it.
Also: n=5 check against a list of every labelled poset."""
import subprocess, itertools, sys
from math import comb, factorial
from functools import lru_cache
from cmath import exp, pi
BIN='./three'  # build first: g++ -O3 -o three three.cpp
@lru_cache(None)
def tab(beta,mode,b,c,amax):
    if b==0 or c==0: return None
    o=subprocess.run([BIN,str(beta),str(mode),str(b),str(c),str(amax)],capture_output=True,text=True).stdout.split('\n')
    return [complex(float(l.split()[1]),float(l.split()[2])) for l in o if l and l[0]!='#']
AM=14
def W(a,b,c,beta,mode):
    if a<c and (mode%10==0 or True): a,c=c,a          # time reversal
    z=exp(-2j*pi*beta); f0=[1+z,z,1][mode%10]
    if c==0: return (1+z)**(a*b)
    if b==0: return f0**(a*c)
    return tab(beta,mode,b,c,AM)[a]
def strict(a,b,c,beta,mode=0):
    z=exp(-2j*pi*beta); f0=[1+z,z,1][mode%10]; w=1+z
    return sum((-1)**(i+j)*comb(c,i)*comb(b,j)*f0**(a*i)*w**((c-i)*j)*W(a,b-j,c-i,beta,mode) for i in range(c+1) for j in range(b+1))
def brute(n,beta):
    prs=list(itertools.combinations(range(n),2)); z=exp(-2j*pi*beta); out={}; seen=set(); once={}
    perms=list(itertools.permutations(range(n)))
    for bits in range(1<<len(prs)):
        r={p for i,p in enumerate(prs) if bits>>i&1}
        if any((x,q) not in r for x,y in r for p,q in r if p==y): continue
        lev=[0]*n
        for x in range(n): lev[x]=max([lev[y]+1 for y,xx in r if xx==x],default=0)
        if max(lev)!=2: continue
        N=[0]*n
        for x,y in r: N[sum((x,v) in r and (v,y) in r for v in range(n))]+=1
        k=N[0]-9*N[1]+16*N[2]-8*(N[3] if n>3 else 0); s=tuple(lev.count(i) for i in range(3))
        im={frozenset((p[x],p[y]) for x,y in r) for p in perms}
        if im&seen: continue
        seen|=im; out[s]=out.get(s,0)+len(im)*z**k; once[s]=once.get(s,0)+z**k
    return out,once
if __name__=="__main__":
    be=0.41; o,_=brute(5,be)
    for s,v in sorted(o.items()):
        a,b,c=s; print(s,"brute",complex(round(v.real,8),round(v.imag,8)),"formula",factorial(5)/factorial(a)/factorial(b)/factorial(c)*strict(a,b,c,be))
