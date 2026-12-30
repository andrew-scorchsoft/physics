"""Sharp constants: sup over family of lowest odd-sector m^2L^2, rigorous rational brackets; degree-verified interpolation."""
from sturm import *
import mpmath as mp, sys
mp.mp.dps=40
Pc=[[mp.mpf(int(c[i].p))/int(c[i].q) for i in range(c.degree()+1)][::-1] for c in P]
def lam(m0,guess):
    q=[mp.polyval(c,m0) for c in Pc][::-1]
    return min(mp.polyroots(q,maxsteps=500,extraprec=400),key=lambda r:abs(r-guess)).real
def crit(lo,hi,sgn):
    g=(mp.sqrt(5)-1)/2;f=lambda t:sgn*lam(t,-5 if hi>10 else -6.5)
    a,b=mp.mpf(lo),mp.mpf(hi)
    for _ in range(90):
        c,d=b-g*(b-a),a+g*(b-a)
        if f(c)>f(d): b=d
        else: a=c
    return (a+b)/2,lam((a+b)/2,-5 if hi>10 else -6.5)
low=lambda m0:min(mp.polyroots([mp.polyval(c,m0) for c in Pc][::-1],maxsteps=500,extraprec=400),key=lambda r:r.real).real
globals()['lam']=lambda m0,g:low(m0)
m1,l1=crit(45,53,1);print('triangle max of lowest mode: m*=',mp.nstr(m1,15),'m^2L^2=',mp.nstr(l1,18))
m2,l2=crit(2.01,3,1);print('boomerang local max: m=',mp.nstr(m2,15),mp.nstr(l2,18)); 
for t in (2,18-2*mp.sqrt(31)):print('boomerang end',mp.nstr(t,12),mp.nstr(low(t),15))
for t in (18+2*mp.sqrt(31),68):print('triangle end',mp.nstr(t,12),mp.nstr(low(t),15))
m3,l3=crit(4.8,5.8,-1);print('boomerang min',mp.nstr(m3,12),mp.nstr(l3,15));m4,l4=crit(5.8,6.8,1);print('boomerang local max 2',mp.nstr(m4,12),mp.nstr(l4,15))
Q=10**10
up=fmpq(int(mp.ceil(l1*Q)),Q);dn=fmpq(int(mp.floor(l1*Q)),Q)
for l in (up,dn):
    print('lambda',l,{n:len(roots_in(at(l),iv)) for n,iv in I.items()})
up=fmpq(int(mp.ceil(l2*Q)),Q);dn=fmpq(int(mp.floor(l2*Q)),Q)
for l in (up,dn): print('boom lambda',l,[(r.str(12),m) for r,m in roots_in(at(l),I['boomerang'])])
if len(sys.argv)>1:   # rigour: check P against exact Gram charpoly at >368 rational points
    n=0
    for x in list(range(-230,230)):
        x=fmpq(x)
        if x in (8,14): continue
        try: p=P_at(x)
        except ZeroDivisionError: continue
        D_=P[12](x)
        assert all(p[k]*D_==P[k](x) for k in range(13)); n+=1
    print('verified at',n,'points (need >= 12*28+31+1=368)')
    a=[P[k].degree() for k in range(13)];print('degrees of cleared coefficients',a)
