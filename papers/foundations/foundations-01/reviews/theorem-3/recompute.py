"""Referee's recomputation of every number in Section 2's comparison, 'Bad pairs', the abstract and Lemma 4's stated limits."""
import math
from math import log2, comb, sqrt
def mu_cubic(n):          # largest mu with mu^3 (d+1)(d+2)(d+4) <= 14 mu + 1/(d+1)^2
    d=2.0**n; g=lambda u:u**3*(d+1)*(d+2)*(d+4)-14*u-1/(d+1)**2
    lo,hi=sqrt(14)/((d+1)*(d+2)*(d+4))**.5,1.0
    if g(hi)<0: return hi
    for _ in range(200):
        mid=(lo+hi)/2; lo,hi=(lo,mid) if g(mid)>0 else (mid,hi)
    return hi
def eps(n,cubic):
    d=2.0**n
    return min(1,mu_cubic(n)*d*(d+1)/(d-1)) if cubic else min(1,sqrt(15)*2**(-n/2)*(d+1)/(d-1))
def omega(n,m,cubic):
    nu=2*(2.0**(n-1)-2.0**(n-m))/((2.0**(n-1)-1)*(2.0**(n-m)+1)); return 2.0**-m+(1-2.0**-m)*(nu+(1-nu)*eps(n,cubic))
best=lambda n,c:min((omega(n,m,c),m) for m in range(1,n+1))
print('eps_n at 4,5,6 (sqrt15 form / cubic):',[(round(eps(n,0),4),round(eps(n,1),4)) for n in (4,5,6)])
print('omega*2^{n/2} at n=2m:',{2*m:round(omega(2*m,m,0)*2**m,4) for m in (2,3,4,5,10,30)}, 'paper bracket at m=3:',3+sqrt(15)*(1+2/63))
print('Cor 7 bracket at n=6:',2+sqrt(15)*(1+2/63))
print('n where best omega <1:',[ (n,round(best(n,0)[0],4),round(best(n,1)[0],4)) for n in range(2,8)])
print('60 pairs: 7*2^-30 = %.3e; omega(60,30) sqrt15 form %.4e, cubic %.4e; best over m %s / %s; bits %.3f'%(7*2.**-30,omega(60,30,0),omega(60,30,1),best(60,0),best(60,1),-log2(best(60,1)[0])))
def KL(w,q): return (w*log2(w/q) if w>0 else 0)+((1-w)*log2((1-w)/(1-q)) if w<1 else 0)
c2=(2+sqrt(2))/4; ch=KL(c2,.75); print('CHSH per pair',ch,'x60 =',60*ch)
print('smallest n with classical chance <=1e-5:',[next(n for n in range(4,99) if best(n,c)[0]<=1e-5) for c in (0,1)],'at n=38,39:',[(n,best(n,0),best(n,1)) for n in (38,39)], '7*2^-19.5=',7*2**-19.5)
print('magic squares: k=',log2(1e5)/log2(9/8),'->',2*math.ceil(log2(1e5)/log2(9/8)),'pairs; ratio to 39:',196/39,'| (sqrt66/9)^113=',(sqrt(66)/9)**113,'^112=',(sqrt(66)/9)**112)
print('ratios: over magic square',.5/(.5*log2(9/8)),' over CHSH',.5/ch,' Lau',log2(35/31)/2,' magic',log2(9/8)/2)
print('ratios at finite n, best m, cubic:',{n:(round(-log2(best(n,1)[0])/(n/2*log2(9/8)),2),round(-log2(best(n,1)[0])/(n*ch),2)) for n in (20,60,120)})
Kt=lambda n,t:sum(comb(n,i)*3**i for i in range(t+1))
W=lambda n,t,p:sum(comb(n,i)*p**i*(1-p)**(n-i) for i in range(t+1))
for c in (0,1):
    r=[]
    for n in range(40,130):
        for t in range(0,8):
            if W(n,t,.01)>=.99 and Kt(n,t)*best(n,c)[0]<=1e-5: r.append((n,t,W(n,t,.01),Kt(n,t)*best(n,c)[0]))
    print('noisy single shot, cubic' if c else 'noisy single shot, sqrt15',r[0],' n=81:',[(t,round(W(81,t,.01),4),'%.2e'%(Kt(81,t)*best(81,c)[0])) for t in (2,3,4)],' n=82, t=3 tail', W(82,3,.01))
    o=[]
    for t in range(0,8):
        q=min(1-1e-15,Kt(60,t)*best(60,c)[0]); w=W(60,t,.01); o.append((round(KL(w,q),3) if w>q else 0,t,round(w,4)))
    print('  60 pairs at 1%: bits by threshold t:',max(o),o[:5])
for name,v in (('depolarising: X,Y,Z equally likely',1-4*.01/3),('a flip that spoils both CHSH axes (Y)',1-.02)):
    print('CHSH at 1% per pair,',name,60*KL(.5+v*sqrt(2)/4,.75))
