# numerical weight-2 check of the i-orbit for class A with P=D8+<4>, everything right-moving
from spectrum_index import *
import cmath
n=0; gi=Lift(Mi,sols[n][:10]); m=gi*gi
V0=fixed_all([Mi,Mj]); r=dict(L1=sub_trivial(V0,[[g.s(V0[:,b]) for b in range(3)] for g in (gi,Lift(Mj,sols[n][10:]))]))
Gk,Gi_,D=dgroup(r['L1'])
import importlib.util
src=open('constant_term.py').read().split("if __name__=='__main__':")[0]; exec(src)
sh,q,mod=extra_A(1); mp=match(Gk,Gi_,D,2,q,4,1)
# K_i elements p_inv+c x
V,GG,GGi=kdata(gi)
def inlat(p): cc=Bi_.dot(p); return all(F(t).denominator==1 for t in cc)
Bi_=vF(np.array(B.inv().tolist(),dtype=object))
def eta_(t):
    z=cmath.exp(2j*pi*t/24)
    for k in range(1,400): z*=1-cmath.exp(2j*pi*t*k)
    return z
def th1(t,s,per): return sum(cmath.exp(1j*pi*t*(s+per*k)**2) for k in range(-60,61))
def D8(t,ab):
    t3=th1(t,0,1); t4=sum((-1)**k*cmath.exp(1j*pi*t*k*k) for k in range(-60,61)); t2=th1(t,.5,1)
    return {(0,0):(t3**8+t4**8)/2,(1,1):(t3**8-t4**8)/2,(1,0):t2**8/2,(0,1):t2**8/2}[ab]
def Theta(t,members): return sum(D8(t,ab)*sum(cmath.exp(1j*pi*t*(l+4*k)**2/4) for k in range(-40,41))*th1(t,float(c),per) for ab,l,c,per in members)
def members(test,per):
    out=[]
    for mu in D:
        p0=Bf.dot(r['L1'].dot(mu)); a,b,l=mp[tuple(mu)]
        for num in range(0,4*per):
            c=F(num,4)
            if test(p0+c*X['i']): out.append(((a,b),l[0],c,per))
    return out
K1=members(inlat,2)   # untwisted: K_i  (check 2x translation closed)
assert inlat(2*X['i']) 
Km=members(lambda p:incoset(m,p),2)
print('K_i classes',[(a,l,str(c)) for a,l,c,_ in K1]); print('-1 coset fixed by i',[(a,l,str(c)) for a,l,c,_ in Km])
def VS(t,a,b):   # V-S trace, shift b, first slot only a
    tot=0
    R=[x/2 for x in range(-13,14)]
    f=lambda s,al: [(x,cmath.exp(1j*pi*t*x*x+2j*pi*x*al)) for x in s]
    ints=[float(x) for x in range(-12,13)]; hf=[x+.5 for x in range(-12,12)]
    def even_odd(s,al,sh): 
        A0=[cmath.exp(1j*pi*t*(x+sh)**2+2j*pi*(x+sh)*al) for x in s]; sg=[(-1)**int(round(x-s[0])) for x in s]
        return sum(A0),sum(A*q for A,q in zip(A0,sg))*( (-1)**int(round(s[0]-(s[0]%1))) )
    P1,Q1=even_odd(ints,a,b); P0,Q0=even_odd(ints,0,0); Vv=(P1*P0**3-Q1*Q0**3)/2
    P1,Q1=even_odd(hf,a,b); P0,Q0=even_odd(hf,0,0); Ss=(P1*P0**3+Q1*Q0**3)/2
    return Vv-Ss
def f1i(t): return -1*VS(t,.5,0)/eta_(t)**4*osc(t,.5)/eta_(t)**6*Theta(t,K1)
t=0.05+1.3j
print('f_{1,i} at large Im (expect -4):',f1i(3j+.1))
for t in (0.05+1.3j,0.02+2.2j,0.02+3j):
    gt=t/(2*t+1); print('f|gamma',f1i(gt)/(2*t+1)**2)
s=0
for t in (.02+3j,):
    for k in range(4): s+=f1i(-1/(t+k))/(t+k)**2
print('sum_k f_{i,i^k}/4 (count -2+4=2 expected):',s/4)
t=.02+3j
print('f_{i,i^k}:',[f1i(-1/(t+k))/(t+k)**2 for k in range(4)])
print('pieces at (i,1): VS',VS(-1/t,.5,0)/eta_(-1/t)**4,'osc',osc(-1/t,.5),'Theta',Theta(-1/t,K1)/eta_(-1/t)**6/t**2)
for tt in (.02+3j,):
    q=cmath.exp(2j*pi*tt)
    print('VS*q^{?}', VS(-1/tt,.5,0)/eta_(-1/tt)**4*cmath.exp(2j*pi*tt*(1/24)*1), VS(tt,0,.5)/eta_(tt)**4)
