import numpy as np, itertools, math
from scipy.optimize import linprog, minimize
# Magic square: largest c with p_L >= c p at all 9 settings. Then D(p||p_L) <= log 1/c at EVERY setting, so for every mu and for parallel copies n log 1/c.
rows=[r for r in itertools.product([1,-1],repeat=3) if np.prod(r)==1]; cols=[c for c in itertools.product([1,-1],repeat=3) if np.prod(c)==-1]
S=list(itertools.product(range(4),repeat=3)); strat=[(f,g) for f in S for g in S]
A=[];b=[]
out=[(i,j,a,c) for i in range(3) for j in range(3) for a in range(4) for c in range(4) if rows[a][j]==cols[c][i]]
print('winning outcomes per setting',len(out)/9)
M=np.zeros((len(out),len(strat)+1))
for k,(i,j,a,c) in enumerate(out):
    M[k,-1]=1/8; M[k,:-1]=[-(f[i]==a and g[j]==c) for f,g in strat]
r=linprog(np.r_[np.zeros(len(strat)),-1],A_ub=M,b_ub=np.zeros(len(out)),A_eq=[np.r_[np.ones(len(strat)),0]],b_eq=[1],method='highs')
c=-r.fun; print('magic square: c=',c,'bits per game',math.log2(1/c),'x30 =',30*math.log2(1/c))
# CHSH at Tsirelson, uniform settings, direct convex minimisation (EM)
p=np.array([[[[ (1+(-1)**(a+b+x*y)/2**.5)/4 for b in(0,1)]for a in(0,1)]for y in(0,1)]for x in(0,1)])
K=np.array([[[[[float(f[x]==a and g[y]==b) for b in(0,1)]for a in(0,1)]for y in(0,1)]for x in(0,1)] for f in itertools.product((0,1),repeat=2) for g in itertools.product((0,1),repeat=2)])
w=np.random.default_rng(0).random(16);w/=w.sum()
for _ in range(20000): q=np.tensordot(w,K,1); w=w*np.tensordot(K,p/q,4)/4
q=np.tensordot(w,K,1);E=(p*np.log2(p/q)).sum()/4; print('CHSH bits per pair',E,'x60 =',60*E)
f=lambda n,m:2**-m+(1-2**-m)*min(1,15**.5*2**(-(n-m+1)/2)*(2**(n-m+1)+1)/(2**(n-m+1)-1))
for n in(6,9,12,15,18,24,30,60,90): 
    m=min(range(1,n+1),key=lambda m:f(n,m)); print('n',n,'best m',m,'omega',f(n,m),'bits',-math.log2(f(n,m)),'n/3-2',n/3-2)
print('n=3m: omega*2^m',[round(f(3*m,m)*2**m,3) for m in range(1,21)])
n=102;print('Theorem E at 1e-31: n=',math.floor(31*math.log2(10)),n-2*math.log2(n)-.72)
