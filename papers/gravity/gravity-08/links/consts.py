"""Does C*(1/3)=0.27073365130479 match a simple closed form? Count how many simple forms come close, against random targets."""
import itertools,math,random
C=.270733651304794
K={'1':1,'pi':math.pi,'e':math.e,'sqrt2':2**.5,'sqrt3':3**.5,'sqrt5':5**.5,'ln2':math.log(2),'ln3':math.log(3),'gamma':.5772156649015329,'zeta3':1.2020569031595942,'phi':(1+5**.5)/2,'catalan':.915965594177219}
F=[]
for (a,x),(b,y) in itertools.product(K.items(),K.items()):
    for i,j in itertools.product((-3,-2,-1,1,2,3),(-2,-1,0,1,2)):
        if j==0 and b!='1' or a=='1' and i!=1: continue
        for n in range(1,13):
            for d in range(1,13):
                if math.gcd(n,d)==1: F.append((n/d*x**i*y**j,f'{n}/{d} {a}^{i} {b}^{j}'))
F=sorted((v,s) for v,s in F if .1<v<.5); V=[v for v,_ in F]; import bisect
def near(c): i=bisect.bisect(V,c); return min(abs(V[k]-c) for k in (i-1,i) if 0<=k<len(V))
print(len(F),'forms; nearest to C*:',sorted((abs(v-C),v,s) for v,s in F)[:3])
r=[near(random.uniform(.2,.34)) for _ in range(4000)]; d=near(C); print('share of random numbers with a match at least this close: %.2f'%(sum(x<=d for x in r)/len(r)))
print('2/e^2',2/math.e**2,'miss %.1e'%(2/math.e**2-C),'| s=1: 1/(2 sqrt2)',8**-.5,'miss %.1e'%(8**-.5-.35404248958851))
