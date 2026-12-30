"""niemeier8.py re-run with its sampled E8,E7,E6,D4 step replaced by exact class lists. usage: ref_niemeier.py weyl.txt"""
import sys, ast, os
from fractions import Fraction as F
from math import gcd
from collections import Counter
ex={}
for l in open(sys.argv[1]):
    if l.startswith('W '):
        _,R,M,ok,ev=l.split(' ',4);sp=set() ;c=Counter()
        for d,m in ast.literal_eval(ev.strip()):
            for i in range(d):
                if gcd(i,d)==1: c[F(i,d)]+=m
        key=tuple(sorted(c.items()));ex.setdefault(R,{}).setdefault((int(M),key),False)
        if ok=='true': ex[R][(int(M),key)]=True
for R in ex: print(R,'exact distinct spectra',len({k[1] for k in ex[R]}),'allowed',sum(ex[R].values()))
src=open('niemeier8.py').read();a='opts[nme]=optE(nme,t,rng)';assert a in src
src=src.replace(a,'opts[nme]={k for k,v in EX[nme].items() if v}')
exec(compile(src,'niemeier8.py','exec'),{'__name__':'x','EX':ex,'__file__':'niemeier8.py'})
