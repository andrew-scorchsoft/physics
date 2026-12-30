from leech import *; import pickle,math,glob
F={}
for f in glob.glob('found*.pkl'):
    for c,g in pickle.load(open(f,'rb')).items(): F.setdefault(c,g)
pickle.dump(F,open('all.pkl','wb'))
print('charpolys',len(F))
fr={frame(c):c for c in F}
def exps(c,N):  # multiplicities of exponents mod N
    m=[0]*N
    for n,k in c:
        for a in range(n):
            if math.gcd(a,n)==1 or n==1: m[a*N//n]+=k
    return m
print([ (s,c) for s,c in fr.items() if '8^4' in s and '1^4' in s])
for c in sorted(F):
    d=dict(c)
    if d.get(6,0)<2: continue
    left=dict(d); left[6]-=2
    left={k:v for k,v in left.items() if v}
    N=math.lcm(6,*left)
    if N%24: continue
    l=exps(left.items(),N); u=N//6
    L0=[l[a]+(4 if a==0 else 0) for a in range(N)]
    S={ (a+r)%N for a in range(N) if L0[a] for r in(0,u,-u)}
    # twisted vacuum energy left
    EL=-1+Fraction(1,4)*sum(Fraction(l[a]*a*(N-a),N*N) for a in range(N))
    k=next(k for k in range(1,N+1) if all(j*k%N in S for j in range(N)))
    print(frame(c),'left',left,'N',N,'E_L',EL,'lam',(EL*N).denominator,'missing',[q for q in range(N) if q not in S],'k',k)
