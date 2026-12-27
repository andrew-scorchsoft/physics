"""Explicit anomaly-free sets for SL(n,C) with half-integer-spin V and as few families as possible.
Solves with two_adic.py, then turns the 2-adic answer into whole numbers. The two smallest sets are
checked by hand in ../REFEREE.md. Labels are ((nu,mu),(nu',mu')) for [nu-bar;mu] of V times [nu'-bar;mu'] of W."""
import two_adic as T, sys
from two_adic import *
from collections import Counter
from math import gcd
from flint import fmpz_mat
def recon(a,bits=500):
    r0,r1,s0,s1=1<<700,a%(1<<700),0,1
    while r1>>300: q=r0//r1; r0,r1,s0,s1=r1,r0-q*r1,s1,s0-q*s1
    return (r1,s1) if s1>0 else (-r1,-s1)
def lattice(V,R,two=True,anom=True):
    cap={}
    old=T.eliminate
    def el(M):
        cap['M']=M; return old(M)
    T.eliminate=el; n,c,v=solve(V,R,two,anom); T.eliminate=old
    # echelon form again, keeping everything
    M=[r[:] for r in cap['M']]; c=len(M[0]); act=list(range(len(M))); cols=list(range(c)); piv={}
    while True:
        b=min(((val(M[i][j]),i,j) for i in act for j in cols if M[i][j]),default=None)
        if b is None: break
        v0,i,j=b; u=pow(M[i][j]>>v0,-1,MOD); M[i]=[(x>>v0)*u%MOD for x in M[i]]
        for r in range(len(M)):
            if r!=i and M[r][j]: f=M[r][j]; M[r]=[(x-f*y)%MOD for x,y in zip(M[r],M[i])]
        M=[[0 if val(x)>=K-300 else x for x in r] for r in M]; act.remove(i); cols.remove(j); piv[j]=i
    # rows: x_j = -sum M x_free ; clear denominators and take integer kernel
    eqs=[]
    for j,i in piv.items():
        fr=[recon(M[i][f]) for f in cols]; L=1
        for _,d in fr: L=L*d//gcd(L,d)
        row=[0]*c; row[j]=L
        for f,(a,d) in zip(cols,fr): row[f]=a*L//d
        eqs.append(row)
    A=fmpz_mat(c,len(eqs)+c,[eqs[j][i] if j<len(eqs) else int(j-len(eqs)==i) for i in range(c) for j in range(len(eqs)+c)]).hnf()
    ker=[[int(A[i,len(eqs)+j]) for j in range(c)] for i in range(c) if all(A[i,j]==0 for j in range(len(eqs)))]
    ker=[[int(x) for x in r] for r in fmpz_mat(ker).lll().tolist()] if ker else []
    g=0
    for r in ker: g=gcd(g,r[-1])
    return n,ker,g
def basis(R,two=True):
    out=[];seen=set(); dual=lambda l:(l[1],l[0]) if l else None
    for l,m in irreps(R,two):
        orb={(l,m),(dual(l),dual(m))}|({(m,l),(dual(m),dual(l))} if two else set()); s=min(orb,key=str)
        if s not in seen: seen.add(s); out.append((l,m))
    return out
if __name__=='__main__':
    D=k(1,2,0); q=lambda y,x=0:k(1,1,y,x)+k(1,1,-y,-x)
    for nm,V,R in (('(2,1)16',[(2,1,F16)],2),('(2,1)16+(1,2)1',[(2,1,F16),(1,2,ONE)],4),('(2,1)16+(1,2)triplet',[(2,1,F16),(1,2,k(1,3,0))],3),
                   ('(2,1)16+(1,2)3 singlets',[(2,1,F16),(1,2,3*ONE)],3),('(2,1)15',[(2,1,F)],3),('(2,1)15+(1,2)doublet',[(2,1,F),(1,2,D)],3),('(2,1)(16+1)',[(2,1,F16+ONE)],4),
                   ('(2,1)15+(1,2)(charge 1/2)',[(2,1,F),(1,2,q(3))],3)):
        n,ker,g=lattice(V,R); print(nm,'n=',n,'rank<=',R,'all N are multiples of',g)
        B=basis(R)
        for r in ker:
            if r[-1]: print('    N=',r[-1],{f'{b}':x for b,x in zip(B,r) if x})
