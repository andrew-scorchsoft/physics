"""Cold-read referee's own recomputation of the closed-form numbers, plus the sharper spectral bound.
Independent of explorations/price-of-conspiracy/scripts."""
import math
from fractions import Fraction as F
from functools import lru_cache
L=math.log2
def simple(N):
    d=2.0**N; return min(1,math.sqrt(15/d)*(d+1)/(d-1))
@lru_cache(None)
def cubic(N):                       # largest mu allowed by the cubic in Lemma 4, turned into Cor 5
    if N<1: return 1.
    d=2.0**N; lo,hi=0.,math.sqrt(15)*d**-1.5*2
    f=lambda u:u**3*(d+1)*(d+2)*(d+4)-14*u-1/(d+1)**2
    for _ in range(200):
        mid=(lo+hi)/2
        if f(mid)>0: hi=mid
        else: lo=mid
    return min(1,hi*d*(d+1)/(d-1))
def omega(n,m,e=cubic): return 2.**-m+(1-2.**-m)*e(n-m+1)
def best(n,e=cubic): return min(omega(n,m,e) for m in range(1,n))
# --- dual polar scheme C_D(2): normalised eigenvalues of the distance-i graphs
br=lambda k:2**k-1
def binom(n,k):
    a=b=1
    for i in range(k): a*=br(n-i); b*=br(i+1)
    return a//b
@lru_cache(None)
def ratios(D):                      # u[j][i] = P_i(j)/k_i
    out=[]
    for j in range(D+1):
        th=2*br(D-j)-br(j); u=[F(1)]
        for i in range(D):
            b=2**(i+1)*br(D-i); c=br(i); a=2*br(D)-b-c
            u.append(((th-a)*u[i]-(c*u[i-1] if i else 0))/b)
        out.append(u)
    return out
def nu_fixed(n,i): return float(max(abs(ratios(n-1)[j][i]) for j in range(1,n)))
@lru_cache(None)
def nu_game(n,m):                   # x,y independent above a random M of dimension m, given one P in M
    N=n-m; k=[binom(N,i)*2**(i*(i+1)//2) for i in range(N+1)]; V=sum(k)
    assert V==math.prod(2**i+1 for i in range(1,N+1))
    return float(max(abs(sum(F(k[i],V)*ratios(n-1)[j][i] for i in range(N+1))) for j in range(1,n)))
def spectral(n,m,nu,e=cubic): return 2.**-m+(1-2.**-m)*(e(n)*(1-nu)+nu)
if __name__=="__main__":
    print("== Theorem 3 as printed"); 
    print("omega(60,20) closed form",omega(60,20,simple),"bits",-L(omega(60,20,simple)))
    print("max over m of omega(3m,m)*2^m",max(omega(3*m,m,simple)*2**m for m in range(1,60)))
    print("pairs for 1e-5: cubic",next(n for n in range(3,99) if best(n)<=1e-5)," closed form",next(n for n in range(3,99) if best(n,simple)<=1e-5))
    print("== Corollary 6")
    pr=math.prod(1/(1+2.**-i) for i in range(1,200)); print("overlap chance limit",pr)
    print("omega(n,n/2)/0.419*2^(n/4):",[(n,round(omega(n,n//2,simple)/.419*2**(n/4),3)) for n in (6,8,10,12,14,20,60)])
    print("printed bound 8*2^(-n/4):",[(n,round(8*2**(-n/4),3)) for n in (6,8,10,12,14)])
    print("Bankston Prop 2, spectral ratio of G_w at distance n/2 vs 2^(-n/2):",[(n,nu_fixed(n,n//2)*2**(n/2)) for n in (4,6,8,10,20,40)])
    print("sharper bound for the half-overlap game, times 2^(n/2):",[(n,round(spectral(n,n//2,2.**(-n/2),simple)*2**(n/2),3), round(spectral(n,n//2,2.**(-n/2),simple),4)) for n in (4,6,8,10,12,20,60)])
    print("== Same idea for the game of Theorem 3")
    for n in (9,12,15,20,30,39,40,60):
        s=min((spectral(n,m,nu_game(n,m)),m) for m in range(1,n)); p=min((omega(n,m),m) for m in range(1,n))
        print(n,"printed %.3g (m=%d, %.2f bits)"%(p[0],p[1],-L(p[0])),"  spectral %.3g (m=%d, %.2f bits)"%(s[0],s[1],-L(s[0])),"nu*2^(n-m)=%.3f"%(nu_game(n,s[1])*2**(n-s[1])))
    print("pairs for 1e-5, spectral:",next(n for n in range(5,60) if min(spectral(n,m,nu_game(n,m)) for m in range(1,n))<=1e-5))
    print("half-overlap game, even n for 1e-5:",next(n for n in range(6,60,2) if spectral(n,n//2,2.**(-n/2))<=1e-5))
    print("== Noise")
    def tail(n,p,t): return sum(math.comb(n,i)*p**i*(1-p)**(n-i) for i in range(t+1))
    K=lambda n,t:sum(math.comb(n,i)*3**i for i in range(t+1))
    def need(p,val):
        for n in range(5,500):
            t=next(t for t in range(n) if tail(n,p,t)>=.99)
            if K(n,t)*val(n)<=1e-5: return n,t
    print("1% errors, printed bound (n,t):",need(.01,best))
    asym=lambda n:min(spectral(n,m,2.2*2.**(m-n)) for m in range(max(1,n//2-3),n//2+4))
    print("1% errors, spectral bound with nu<=2.2*2^(m-n) (n,t):",need(.01,asym))
    kl=lambda w,o:w*L(w/o)+((1-w)*L((1-w)/(1-o)) if w<1 else 0)
    print("60 pairs 1% bits",max((kl(tail(60,.01,t),K(60,t)*best(60)),t) for t in range(3) if K(60,t)*best(60)<tail(60,.01,t)))
    c=math.cos(math.pi/8)**2; v=1-4*.01/3
    print("CHSH per pair",kl(c,.75),"x60",60*kl(c,.75)," 1% noise x60",60*kl(.5+v*math.sqrt(2)/4,.75))
    print("== Others: 113 squares",(math.sqrt(66)/9)**113,"112:",(math.sqrt(66)/9)**112,"Lau bits/pair",L(35/31)/2,"magic square bits/pair",L(9/8)/2,"ratios",(1/3)/(L(9/8)/2),(1/3)/kl(c,.75))
    print("proved sequentially-optimal magic square pairs for 1e-5 (8/9 per game):",2*math.ceil(math.log(1e-5)/math.log(8/9)))
    print("== Table 1");
    for nm,p in (("Rauch",7.4e-21),("Giustina",3.74e-31),("Handsteiner",3.96e-33),("Storz",1e-108)):
        n=math.floor(-L(p)); print(nm,n,n-2*L(n)-L(math.pi**2/6)-10)
